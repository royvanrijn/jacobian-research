# Reversals of the joint Borell and averaged stack values

Fix \(0<\rho<1\) and \(0<s<\infty\). Use \(F_s\) for the
summed Borell functional and \(L_{s,\rho}\) for the
three-order averaged quantile-stack stability in (BS5).
The regular three-cell simplex \(T\) fails to be a local
maximizer of either functional. In fact there are ordinary
balanced planar partitions arbitrarily close to \(T\) with
both \(F_s(A)>F_s(T)\) and \(L_{s,\rho}(A)>L_{s,\rho}(T)\).
The same partitions have \(S_\rho(A)<S_\rho(T)\).
They are compact normal graph perturbations of one simplex
facet. Each perturbation uses one ordinary partition with
all three Gaussian masses preserved exactly.

[The joint functionals and their exact dissipation](THREE_CELL_JOINT_BORELL_STACKING.md)

## Compact radial twists at high correlation

Let \(L_{s,\rho}(A)\) be the mean stability of the three
quantile-stack orders in (BS5), at heat time \(s>0\) and
correlation \(0<\rho<1\). There are ordinary balanced planar
partitions arbitrarily close to the regular simplex \(T\),
equal to \(T\) outside a compact annulus, for which
\[
                         L_{s,\rho}(A)>L_{s,\rho}(T)
\]
at a fixed finite positive \(s\) and every sufficiently
large \(\rho<1\), with the rate threshold depending on the
chosen shape and time. For each such fixed \(\rho\), the
comparison has the opposite strict sign at \(s=0\) and at
all sufficiently large \(s\). Thus the sign of a full
averaged stack comparison can reverse twice on a single
balanced input.

## The Gaussian areas of smoothed graphs

Write \(u_i=P_s f_i\), \(v_i=\Phi^{-1}(u_i)\), and
\(\mathcal I(u)=\phi(\Phi^{-1}u)\).
The mean Gaussian interfacial perimeter of the three stack
orders is
\[
 \mathcal P_s(A)=\frac23\sum_i \mathcal B_s(f_i),\qquad
 \mathcal B_s(f)=\int\sqrt{\mathcal I(P_s f)^2+|\nabla P_s f|^2}\,d\gamma .
                                                                  \tag{SV1}
\]
Indeed each outside graph has density
\(\phi(v_i)\sqrt{1+|\nabla v_i|^2}\) over the base Gaussian
measure. Each index is outside in two of the three orders.
The two graphs in a fixed order are disjoint at every
finite base point.

For \(u=P_s f\), let \(v=\Phi^{-1}(u)\), \(a=\nabla v\) and
\(\mathsf H=\nabla^2v\). The derivative of the Bobkov area
functional is
\[
 \frac{d}{ds}\mathcal B_s(f)=
 -\int\frac{\phi(v)}{\sqrt{1+|a|^2}}
       \left(\|\mathsf H\|_{\mathrm F}^2
             -\frac{|\mathsf Ha|^2}{1+|a|^2}\right)d\gamma .
                                                                  \tag{SV2}
\]
For a derivation set \(g=\nabla u\),
\(Z=(\mathcal I(u),g)\) and \(F=|Z|\).
The equations \(\partial_s u=\mathcal L u\) and
\(\partial_sg=(\mathcal L-1)g\), where
\(\mathcal L=\Delta-x\cdot\nabla\), give
\((\mathcal L-\partial_s)F=|g|^2/F\) plus the sum of the
quadratic Hessian terms of \((u,g)\mapsto F\).
In that Hessian sum the term
\(\mathcal I\mathcal I''|g|^2/F=-|g|^2/F\) cancels the
first contribution. Each remaining term is
\(F^{-1}\) times the squared length of
\(\partial_j Z\) after orthogonal projection off \(Z\).
Since \(Z=\mathcal I(u)(1,a)\), the derivative of
\(\mathcal I(u)\) is removed by the projection.
The remaining projected square is
\(\mathcal I(u)^2(|\partial_j a|^2
                  -|\partial_j a\cdot a|^2/(1+|a|^2))\).
Integration against the Gaussian measure gives (SV2).

The scalar flow is the Bobkov functional considered by
[Carlen and Kerce, equation (1.7)](https://www.kerce.net/papers/on_cases_of_equality_in_bobkovs_inequlaity.pdf#page=3).

For convergence and differentiation, write \(h=e^{-s}\) and
\(\sigma=\sqrt{1-h^2}\). The quantile gradient bound is
\(|\nabla v|\le h/\sigma\). A second derivative bound is
\[
                 \|\nabla^2v\|_{\mathrm F}
                    \le C_d(h/\sigma)^2(1+|v|).              \tag{SV3}
\]
Indeed \(\nabla^2u=(h/\sigma)^2\mathbb E[(ZZ^\top-\mathrm{Id})
f(hx+\sigma Z)]\) for standard Gaussian \(Z\).
Each centered entry can be estimated on the smaller of the
event and its complement. At probability \(p\le1/2\),
Gaussian layer cake bounds its absolute integral by
\(C_d p(1+\log(1/p))\). Mills bounds give
\(p(1+\log(1/p))/\mathcal I(p)\le
 C(1+|\Phi^{-1}(p)|)\). Using
\(\nabla^2v=\nabla^2u/\mathcal I(u)+v\,a a^\top\)
proves (SV3). These estimates and the Lipschitz bound for
\(v\) make the right side of (SV2) integrable. The
derivatives of \(u\) through order three are bounded by
direct Gaussian differentiation on each closed interval
of positive heat times. The derivatives of \(F\) in
\((u,g)\) of first order are bounded by \(1+|v|\).
Thus \(\partial_sF\) is integrably dominated on such intervals.
To integrate \(\mathcal L F\), use compact smooth Gaussian
cutoffs and the symmetry of \(\mathcal L\). Its integral
vanishes on removing the cutoffs because \(F\) is bounded
and the displayed expression for \((\mathcal L-\partial_s)F\)
is integrable.

## Use the same late tensor as in Borell dissipation

For balanced \(f_i\), use \(q=\Phi^{-1}(1/3)\), \(I=\phi(q)\)
and the tensors \(B_i=C_i+(q/I)b_i b_i^\top\) in (BS3).
Mehler differentiation gives
\[
 \lim_{s\to\infty}h^{-1}\nabla u_i=b_i,\qquad
 \lim_{s\to\infty}h^{-2}\nabla^2u_i=C_i,\qquad
 \lim_{s\to\infty}h^{-2}\nabla^2v_i=B_i/I
\]
pointwise. To obtain the first two limits, shift and scale
the Gaussian integral in \(Z\) back to its source variable,
then use the \(L^1\) limits of its polynomial-weighted
densities. Formula (SV3) and \(|v_i(x)|\le |v_i(0)|+
(h/\sigma)|x|\) give domination of the scaled squared Hessian.
Therefore the integrand in (SV2), divided by \(h^4\), has
integral tending to \(\|B_i\|_{\mathrm F}^2/I\).
Also \(\mathcal B_s(f_i)\to I\), by bounded convergence.
Integration from \(s\) to infinity now gives
\[
               \mathcal P_s(A)
                 =2I+\frac{e^{-4s}}{6I}
                           \sum_i\|B_i\|_{\mathrm F}^2
                     +o(e^{-4s}).                           \tag{SV4}
\]

Choose a nonzero smooth \(H\) supported in a compact
subinterval of \((0,\infty)\) with zero mean under both
\(\Gamma(3/2,1)\) and \(\Gamma(2,1)\).
Such an \(H\) is any nonzero linear combination in the
common null space of the two means on three disjoint
smooth bumps. Rotate the actual circular simplex slices by
\(\epsilon H(|x|^2/2)\). The resulting partition is balanced,
ordinary, and equal to \(T\) off the annulus. The moment
formula giving (BS4) applies to any such \(H\), with
\(m_1,m_2\) its corresponding tilted second moments.
Both are positive, so
\(\sum_i\|B_i(A_\epsilon)\|^2<\sum_i\|B_i(T)\|^2\)
for sufficiently small nonzero \(\epsilon\).
Choosing any sufficiently large finite \(s\) after this
choice makes \(\mathcal P_s(A_\epsilon)<\mathcal P_s(T)\).

For completeness, the near-one stability asymptotic for
these stack graphs follows directly by integrating the
Gaussian midpoint. Put \(e=\sqrt{2(1-\rho)}\).
For a subgraph threshold \(v(x)\), conditional on the base
midpoint \(x\) and on the normalized displacement \((w,z)\),
the two outcomes differ on the interval of auxiliary
midpoints between \(v(x+ew/2)-ez/2\) and
\(v(x-ew/2)+ez/2\). Its length divided by \(e\) tends to
\(|\nabla v(x)\cdot w-z|\), and domination follows by the
Lipschitz bound on \(v\). The auxiliary midpoint density
tends to \(\phi(v(x))\) there. The expected absolute
linear Gaussian displacement is
\(\sqrt{2/\pi}\sqrt{1+|\nabla v(x)|^2}\).
For two disjoint graphs, at every fixed base midpoint and
displacement the two crossing intervals are disjoint for
small enough \(e\), since the thresholds are distinct at
that base point. The sum of the two single-graph
dominations still applies. Thus
\[
  \lim_{\rho\uparrow1}
    \frac{1-L_{s,\rho}(A)}{\sqrt{2(1-\rho)}}
          =\sqrt{\frac2\pi}\,\mathcal P_s(A).
\]
The strictly smaller area proves the stated stack value
gain for each chosen twist and time. At time zero the twist
is strictly worse by equal-width circular alignment. At
large time for each fixed \(\rho<1\), the simplex has the
strictly better centroid coefficient in (BS7). Continuity
gives both sign reversals.

[Joint stack dissipation, late tensor, and centroid tail (BS1–BS7)](THREE_CELL_JOINT_BORELL_STACKING.md)

## Numerical screen

Using the explicit polynomial \(H(t)=t^2-9t/2+3\) and
\(\epsilon=.035\), the area difference
\(\mathcal P_s(A_\epsilon)-\mathcal P_s(T)\) at \(s=.75\)
is approximately \(-3.74460\cdot10^{-5}\), agreeing across
two radial and angular meshes. The area computation
uses differentiated polar Fourier–Bessel integrals.
For the full value, two separately scrambled Sobol meshes
of size \(2^{17}\) give the following paired differences
at this same heat time. The sign of the twist was averaged
within each sample to cancel odd-order response. These
are floating-point results.

| \(\rho\) | \(L_{s,\rho}(A_\epsilon)-L_{s,\rho}(T)\) |
| --- | ---: |
| .998 | \(-1.13\cdot10^{-7}\) |
| .999 | \(+3.20\cdot10^{-7}\) |
| .9995 | \(+4.47\cdot10^{-7}\) |
| .9999 | \(+3.52\cdot10^{-7}\) |

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_borell_stack_perimeter.py
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/explore_three_cell_borell_stack_high_correlation.py --rates .998 .999 .9995 .9999 --times .75 --seeds 2027 5179 --exponent 17 --source 320 --modes 66 --grid 190 --correlation-nodes 100

A stack comparison restricted to actual maximizing inputs
remains open. A universal interior ordering based only on
ordinary balance, common endpoint geometry, or small
distance from the simplex fails.

## Quantile derivative near a distant open ray

Use coordinates \((t,n)\) with the facet on \(t>0,n=0\).
The cell \(i\) above it is the sector
\(\{n\ge0,\ t\ge -n/\sqrt3\}\), its neighbor \(j\) is the
reflection across \(n=0\), and the spectator \(k\) lies
in \(t\le0\). Set
\[
 h=e^{-s},\qquad \sigma^2=1-h^2,\qquad a=h/\sigma,\qquad
 v_i=\Phi^{-1}(P_s1_{T_i}).
\]
For \(\mu=a n,\ \tau=a t\) write
\[
 P_s1_{T_i}(t,n)=\Phi(\mu)-\varepsilon(\tau,\mu),\qquad
 \varepsilon(\tau,\mu)
   =\int_0^\infty \phi(w-\mu)\overline\Phi(\tau+w/\sqrt3)\,dw .
                                                               \tag{SF1}
\]
Introduce \(D_i(t,n)=a n-v_i(t,n)\) and
\(\delta_i(t,n)=a-\partial_n v_i(t,n)\).
Both are nonnegative, by the halfspace inclusion and the
quantile gradient bound. On the reflected cell use
\(D_j(t,n)=D_i(t,-n)\) and \(\delta_j(t,n)=\delta_i(t,-n)\).

For fixed \(s\), the Gaussian averages of \(D_i(t,N)\) and
\(\delta_i(t,N)\) for \(N\sim N(0,\sigma^2)\) are at most
\(C_s\overline\Phi(at)\) when \(t\ge0\). For \(t<0\), they
are bounded by \(C_s(1+|t|)\). To prove the first bounds,
\[
 \frac{\varepsilon}{\phi(\mu)}
   \le \overline\Phi(\tau)
       \int_0^\infty e^{(\mu-\tau/\sqrt3)w-2w^2/3}\,dw .
                                                               \tag{SF2}
\]
Use the Gaussian tail inequality
\(\overline\Phi(\tau+z)\le e^{-\tau z-z^2/2}\overline\Phi(\tau)\)
for \(z\ge0\).
The \(\mu\) distribution in this average is \(N(0,h^2)\).
After averaging the right side, with or without a factor
\(\mu_+\), its \(w\) integrand is bounded by
\(C_s(1+w)e^{-(2/3-h^2/2)w^2}\overline\Phi(\tau)\).
Here \(2/3-h^2/2>0\).

For \(D_i\), when \(\mu\le0\) use
\(\Phi(v_i)\ge\Phi(\tau)\Phi(\mu)\) and
\((\log\Phi)'(z)\ge(\log\Phi)'(0)>0\) on \(z\le0\).
These give \(D_i\le C\overline\Phi(\tau)\).
When \(\mu\ge0\), the same probability bound gives
\(v_i\ge\Phi^{-1}(1/4)\). The density \(\phi\) on
\([v_i,\mu]\) is bounded below by \(c\phi(\mu)\),
so \(D_i\le C\varepsilon/\phi(\mu)\).
For \(\delta_i\), differentiation under the integral for
\(P_s1_{T_i}\), followed by an integration by parts in \(w\),
gives \(\partial_\mu (P_s1_{T_i})\ge\phi(\mu)\Phi(\tau)\).
The concavity tangent bound for
\(\mathcal I(u)=\phi(\Phi^{-1}u)\) gives
\(\phi(v_i)\le\phi(\mu)+\mu_+\varepsilon\), because
\(\mathcal I'(\Phi(\mu))=-\mu\). Consequently
\(\delta_i\le a(\overline\Phi(\tau)+\mu_+\varepsilon/\phi(\mu))\).
Combine these with (SF2). For \(t<0\), the quantile
gradient bound and \(v_i(0)=\Phi^{-1}(1/3)\) imply
the stated polynomial bound.

There is also a lower bound, uniform on \(|n|\le1\)
for sufficiently large \(t\),
\[
                  \delta_i(t,n)\ge c_s t^{-3}e^{-a^2t^2/2}.
                                                               \tag{SF3}
\]
Indeed
\[
 \frac{\phi(v_i)}a\delta_i
  =\phi(v_i)-\phi(\mu)+\partial_\mu\varepsilon
  =\int_0^\infty w\phi(w-\mu)\overline\Phi(\tau+w/\sqrt3)\,dw
       +O_s(\varepsilon^2).
\]
The remainder follows from Taylor expansion of
\(\mathcal I(\Phi(\mu)-\varepsilon)\) for bounded \(\mu\).
In the positive integral restrict \(1/\tau\le w\le2/\tau\).
Mills bounds make this contribution at least
\(c_s\tau^{-2}\overline\Phi(\tau)\), while (SF2) bounds
\(\varepsilon\) above by \(C_s\tau^{-1}\overline\Phi(\tau)\)
for bounded \(\mu\). The remainder is negligible by this
comparison, proving (SF3).

## The signs of the synthesized scores

For label indices \(i,\ell\) and sign \(+\) or \(-\) define
\[
 H^\pm_{i\ell}(X)=\mathbb E\left[
   \Phi\left(\frac{v_\ell(Y)\mp\rho v_i(X)}{\sqrt d}\right)
   \,\middle|\, X\right],
 \qquad d=1-\rho^2 ,
\]
where \(Y=\rho X+\sqrt d\,Z\) conditionally.
The first-variation scores in original indicator
coordinates are
\[
 G_i^{F}=P_s H^+_{ii},\qquad
 G_i^{L}=\frac13P_s\left(4H^+_{ii}+\sum_{\ell\ne i}H^-_{i\ell}\right).
                                                               \tag{SF4}
\]
In each case the first variation is twice the score
pairing. These formulas are the first derivative of the
bivariate normal probability in its first threshold,
followed by self-adjointness of \(P_s\) and exchange
symmetry of the two observations. The factor \(4/3\)
and the two opposite-threshold terms in \(G^L\) come
from the full average (BS5).

To compute the normal derivatives at \(x=(R,0)\), take
\[
 X\sim N((hR,0),\sigma^2\mathrm{Id}),\qquad
 Y=\rho X+\sqrt d\, Z .
\]
Then \(\partial_n(P_s H^\pm_{i\ell})(R,0)\) equals
\[
 \frac{h\rho}{\sqrt d}\,
 \mathbb E\left[\omega^\pm_{i\ell}
    \big(\partial_n v_\ell(Y)\mp\partial_n v_i(X)\big)\right],
 \quad
 \omega^\pm_{i\ell}
    =\phi\left(\frac{v_\ell(Y)\mp\rho v_i(X)}{\sqrt d}\right).
                                                               \tag{SF5}
\]
The quantile gradient bound permits ordinary differentiation
in these integrals. In the diagonal positive term the
gradient difference is \(\delta_i(X)-\delta_i(Y)\).

Let \(V=1-\rho^2h^2\), the variance of \(Y_t\). The averaged
upper bounds from (SF2), integrated in \(X_t\), give
\[
 \mathbb E[\delta_i(X)+D_i(X)+D_j(X)]\le C_{s,\rho}e^{-\kappa_+R^2},
 \qquad
 \kappa_+=\frac{a^2h^2}{2(1+a^2\sigma^2)}
          =\frac{h^4}{2(1-h^4)} .                            \tag{SF6}
\]
For \(X_t\ge0\) complete the Gaussian square against
\(e^{-a^2X_t^2/2}\). The negative \(X_t\) tail bounded
by the polynomial majorant above decays faster than
this rate.

The negative diagonal term has a lower bound
\[
 M(R):=\mathbb E[\omega^+_{ii}\delta_i(Y)]
     \ge c_{s,\rho}R^{-3} e^{-\kappa_-R^2},\qquad
 \kappa_-=\frac{a^2\rho^2h^2}{2(1+a^2V)}
         =\frac{\rho^2h^4}{2(1-\rho^2h^4)}<\kappa_+ .
                                                               \tag{SF7}
\]
For this bound restrict \(|X_n|,|Y_n|\le1\), an event of
fixed positive probability independent of the tangential
coordinates. In the tangential Gaussian integral choose
\(Y_t\) within one of \(y_*=\rho hR/(1+a^2V)\).
The conditional mean of \(X_t\) there is
\[
 hR+\frac{\rho\sigma^2}{V}(Y_t-\rho hR)
   =hR\left(1-\frac{\rho^2 h^2}{1+a^2V}\right)+O_s(1).
\]
Restrict \(X_t\) to a unit neighborhood of its conditional
mean, with fixed positive conditional probability.
Both tangential coordinates now grow linearly in \(R\).
On these windows (SF1) makes both probits bounded,
so \(\omega^+_{ii}\) is bounded below by a strictly
positive constant. Apply (SF3). The product of its
Gaussian factor with the marginal \(Y_t\) density is
\(e^{-\kappa_-R^2}\) times a fixed quadratic Gaussian
centered at \(y_*\). This gives (SF7).

For the opposite incident label \(j\), the gradient factor
in (SF5) equals \(\delta_j(Y)-\delta_i(X)\).
Reflect both normal coordinates inside its first term.
The weight after reflection becomes
\[
 \phi\left(\frac{a(Y_n-\rho X_n)-D_i(Y)-\rho D_j(X)}{\sqrt d}\right).
\]
The diagonal weight is the same expression with
\(+\rho D_i(X)\) in place of \(-\rho D_j(X)\).
Their difference in absolute value is bounded by
\(C_\rho(D_i(X)+D_j(X))\), since \(\phi\) is Lipschitz.
Reflection preserves the joint law and takes
\(\delta_j(Y)\) to \(\delta_i(Y)\). Thus the positive
part represented by \(\mathbb E[\omega^-_{ij}\delta_j(Y)]\)
equals \(M(R)+O_{s,\rho}(e^{-\kappa_+R^2})\).

For the spectator \(k\), the halfspace inclusion gives
\(v_k(Y)\le-a Y_t\), and \(v_i(X)\le a X_n\). Hence
\[
 \omega^-_{ik}\le C
       \exp\left(-\frac{a^2}{2d}(Y_t-\rho X_n)_+^2\right).
\]
The scalar \(Y_t-\rho X_n\) is Gaussian with mean
\(\rho hR\) and variance \(V+\rho^2\sigma^2\), since the
tangential pair is independent of \(X_n\).
Its expected weight is bounded by \(C e^{-\kappa_kR^2}\),
where
\[
 \kappa_k=\frac{a^2\rho^2 h^2}{2(d+a^2(V+\rho^2\sigma^2))}
           >\kappa_- .
\]
The Gaussian square on the positive half-line gives this
bound, and the negative half-line probability decays
strictly faster. The strict denominator comparison is
\(d+a^2(V+\rho^2\sigma^2)=1+a^2V-\rho^2\sigma^2\).
The spectator gradient factor in (SF5) is bounded by
\(2a\), so its entire contribution decays faster than \(M(R)\).

It follows that \(\partial_n G_i^F(R,0)<0\) and
\(\partial_n G_i^L(R,0)<0\) for all sufficiently large \(R\).
For \(G^L\), the contribution inside the common positive
prefactor is \(-4M(R)+M(R)+o(M(R))\).
Reflection gives, for either score,
\(G_i-G_j=0\) along the facet and
\(\partial_n(G_i-G_j)=2\partial_n G_i<0\)
on its sufficiently distant part.

## Balanced supported transfers and the strict value changes

Fix a compact open interval in the distant range where
both normal derivatives are strictly negative.
Move only the \(i,j\) interface on that interval,
putting its normal coordinate at \(-\lambda\eta(t)\).
Take a sequence of real smooth speeds supported there
with zero \(\phi(t)\,dt\) mean, weak limit zero and
nonvanishing weighted squared norm. For example take
\(\chi(t)\cos(mt)\) with a fixed smooth nonzero compact
envelope \(\chi\), then subtract a multiple of one fixed
smooth speed whose weighted mean is nonzero. That multiple
tends to zero. Exact Gaussian balance can be restored by a
second implicit-function correction on the same facet.
For each fixed speed the first mass derivative vanishes
by its weighted mean, and the second mass derivative
vanishes because \(\phi'(0)=0\). The correction is
\(O(\lambda^3)\). The spectator is unaffected.

The second variation for either functional is
\[
 -2\int \partial_n(G_i-G_j)(t,0)\,\eta(t)^2
                  \phi(t)\phi(0)\,dt + Q_s(\eta),
                                                               \tag{SF8}
\]
where \(Q_s\) is the second derivative of the probability
functional in the smoothed perturbations. For the linear
part, integrate the original fixed score difference over
the transferred strip. Since the difference vanishes on
the facet, its integral has second derivative
\(-\partial_n(G_i-G_j)\eta^2\) times the facet density.
The first-variation score pairing carries factor two.

For the other term, the first derivative of a smoothed
cell probability along the graph perturbation is a
Gaussian integral of \(\eta(t)\) on the compact facet.
It tends to zero pointwise as \(m\to\infty\) by weak
convergence. Its absolute value is bounded uniformly in
\(m\) by
\(C\exp(-(|hx|-M)_+^2/(2\sigma^2))\).
For each label and its complement an interior ball
outside the graph variation gives a probability lower
bound \(c\exp(-(|hx|+M')^2/(2\sigma^2))\), uniform for
small graph amplitudes of each fixed perturbation.
The denominator \(\mathcal I(u_i)\) is at least a
positive constant times \(\min(u_i,1-u_i)\). Thus the
normalized derivative used by the Hessian of
\(J_{\pm\rho}\) is bounded by \(C e^{C|x|}\).
The second derivatives of \(J_{\pm\rho}\) are bounded
Gaussian probit weights times one or two such
normalizing inverses. This proves dominated
convergence \(Q_s(\eta_m)\to0\) under the joint
Gaussian observation law. The same compact-kernel bounds
with polynomial factors justify differentiating each
fixed graph path twice. The exact mass correction
does not contribute at second order. The first
term of (SF8) stays strictly positive for the chosen
sequence, so sufficiently high frequency raises both
surrogate values at all sufficiently small nonzero
graph amplitudes.

For the ordinary stability \(S_\rho\) the same
score calculation uses \(T_\rho1_{T_i}\) in place
of \(G_i\). By (SF1) and the displayed lower bound on
\(\partial_\mu(P_s1_{T_i})\), now at \(h=\rho\), its
pairwise normal derivative into \(i\) is strictly
positive on the entire open facet. The quadratic
interaction of the two switched strips has as its
second-order coefficient a compact Gaussian
face kernel acting on \(\eta\). It tends to zero on
the same weakly vanishing sequence. Thus the
ordinary stability strictly decreases along the
chosen transfer. Finally the strict centroid tail
ordering (BS7) favors \(T\) for the perturbed
partition. For each fixed \((s,\rho)\)
the resulting averaged-stack trajectory has a
negative comparison at time zero, a positive
comparison at time \(s\), and a negative comparison
at sufficiently late times. All three comparisons
use the same balanced endpoint partition.

## Uniform obstruction to a finite-window average

Fix any compact rectangle
\([s_0,s_1]\times[\rho_0,\rho_1]\subset(0,\infty)\times(0,1)\).
A single ordinary balanced compact facet perturbation
makes both surrogate values strictly exceed their simplex
values throughout this rectangle. It has strictly smaller
ordinary stability throughout the rate band.

In fact the two positive exponent gaps in (SF6)–(SF7)
and the spectator estimate have positive minima on the
rectangle. All constants in the distance and Gaussian
estimates can be chosen uniformly there. In particular the
conditional variances are bounded away from zero and the
means of the tangential intervals in (SF7) grow at a uniform
positive rate. The ratios of the positive error terms
to the negative diagonal lower bound tend to zero uniformly
as \(R\to\infty\). Choose a common compact facet interval
where both score derivatives are strictly negative for all
parameters. By continuity on that interval and on the
parameter rectangle, their negatives have positive lower
bounds. The smoothed first derivatives of the oscillatory
graph speeds tend to zero uniformly in the parameters at
each \(x\), by integration by parts on the fixed support.
Their common Gaussian domination in (SF8) has uniform
constants because \(s_0>0\) and \(\rho_1<1\).
Thus the second variations are strictly positive uniformly
for all sufficiently high frequencies. At that frequency,
the second graph derivatives are continuous jointly in
the parameters and the graph amplitude, by the same
domination. Taylor expansion then gives the claimed
strict signs for one sufficiently small nonzero amplitude.
The negative sign for ordinary stability follows in
the same way on the compact rate band.

Any nonnegative time average of these surrogate values,
with nonzero weight supported on a compact positive-time
interval, is therefore also locally improved by the same
kind of perturbation. An integrated approach can still
use the endpoint region, unbounded time support, signed
weights, or consequences of actual noise-stability
maximality.

## Nonnegative finite-horizon time averages

Fix \(0<\rho<1\). Let \(dw\) be a nonzero nonnegative
measure on \((0,S]\) for some finite \(S\), with
\[
                        \int_{(0,S]}
                    (1-e^{-2s})^{-1/2}\,dw(s)<\infty .
\]
This includes bounded time densities on \([0,S]\).
Then the regular simplex fails to be a local maximizer of
either \(\int F_s(A)\,dw(s)\) or
\(\int L_{s,\rho}(A)\,dw(s)\).
The improvement is realized by a balanced ordinary
compact facet perturbation with strictly smaller
ordinary stability at \(\rho\). The hypothesis allows continuous weights extending to
time zero. Signed weights, a time-zero atom and
infinite time support require separate analysis.

### Averaged normal scores

Retain \(h=e^{-s}\), \(\sigma=\sqrt{1-h^2}\), \(a=h/\sigma\),
and the three exponents \(\kappa_+(s),\kappa_-(s),\kappa_k(s)\)
from (SF6), (SF7), and the spectator estimate.
The upper estimates in (SF6) extend uniformly down to \(s=0+\)
in the form
\[
 \mathbb E[\delta_i(X)+D_i(X)+D_j(X)]
             \le C_\rho(1+a)e^{-\kappa_+(s)R^2}.            \tag{FH1}
\]
Indeed in the Gaussian normal average of (SF2) the
coefficient \(2/3-h^2/2\) is at least \(1/6\).
The charge for \(\delta_i\) carries the factor \(a\).
For \(X_t<0\), use \(D_i\le C(1+a|X_t|+a|X_n|)\)
and \(\delta_i\le2a\). Integrating the truncated Gaussian
in \(X_t\) and its independent normal variable, with
\(a\sigma=h\le1\), gives a majorant
\(C(1+a)e^{-h^2R^2/(2\sigma^2)}\).
This is bounded as in (FH1). The positive spectator
contribution has bound \(C_\rho a\,e^{-\kappa_k(s)R^2}\)
uniform down to zero, by the Gaussian integral following
(SF7). The common \(h\rho/\sqrt{1-\rho^2}\) in (SF5)
is bounded at fixed \(\rho\). The remaining negative
term is a positive multiple of \(M(R)\) for either
functional, by the cancellation of the reflected
opposite-label charge for \(L\).

Take \(S\) to be the upper support endpoint of \(dw\).
The positive exponents satisfy
\[
 K:=\min\left(\kappa_+(S),\ \min_{0\le s\le S}\kappa_k(s)\right)
                         >\kappa_-(S).
\]
Here \(\kappa_+\) and \(\kappa_-\) are decreasing in \(s\),
and \(\kappa_k\) extends continuously to \(s=0\) with
value \(\kappa_-(0)=\rho^2/[2(1-\rho^2)]>\kappa_-(S)\).
At positive \(s\), use the strict comparison
\(\kappa_k(s)>\kappa_-(s)\).
Choose \(s_1<S\) sufficiently close to \(S\) that
\(\kappa_-(s_1)<K\). The interval \([s_1,S]\) has positive
weight. The lower estimate (SF7) is uniform there and
gives a contribution at least
\(c R^{-3}e^{-\kappa_-(s_1)R^2}\) to the averaged
negative term. All positive terms are bounded in
absolute value by
\(C e^{-K R^2}\int(1+a)\,dw\), which is finite by
hypothesis. Hence each averaged effective pair score
has strictly negative normal derivative on a sufficiently
distant compact facet interval.

### Uniform control of the differentiated averaged values

For a fixed smooth compact facet graph path with exact
volume corrections as in (SF8), let \(u_i^\lambda=P_s
f_i^\lambda\) denote its smoothed labels. For small
\(\lambda\), the two moved cells remain monotone in
opposite normal directions. For example the upper
cell is \(n\ge\max(-b_\lambda(t),-\sqrt3\,t)\), with
\(b_\lambda\) supported on the distant interval. The
first derivative in \(\lambda\) of its smoothed indicator
is bounded in magnitude by
\(\|\partial_\lambda b_\lambda\|_\infty/h\) times the
gradient in the physical normal direction of the smoothed
cell. This follows by expressing both derivatives as
Gaussian face integrals. In the fixed normal direction
all graph contributions to the spatial derivative have
one sign, including the unperturbed second ray.
The same reasoning applies to the lower cell with its
opposite normal. Therefore
\[
 \frac{|\partial_\lambda u_i^\lambda|}
      {\mathcal I(u_i^\lambda)}\le \frac{C}{\sigma}.
                                                               \tag{FH2}
\]
In the oscillatory construction the \(C\) at \(\lambda=0\)
can be chosen independent of frequency because the speeds
are uniformly bounded. The third label does not move.

For either sign of the bivariate probit weight, one has
\[
 \mathbb E_\rho k_{\pm\rho}\left(
   \Phi^{-1}(u_i^\lambda(X)),\Phi^{-1}(u_j^\lambda(Y))\right)
                    \le C_\rho \sigma^2                      \tag{FH3}
\]
uniformly at small \(s>0\) and small \(\lambda\) on any
one fixed graph path. For a proof, the conditional
probability of a label change from the label at \(hx\)
is bounded by the Gaussian tail of the distance from
\(hx\) to its boundary in units of \(\sigma\).
As in (BS8), Mills bounds and the Gaussian probit density
bound the weight above by the exponential of a negative
constant times the two squared boundary distances in
those units. Each label boundary is contained in the
union of finitely many Lipschitz graphs, with uniform
constants along the fixed path. For a Lipschitz graph
\(n=g(t)\) with slope bound \(C_0\),
\[
 \operatorname{dist}((t,n),\operatorname{graph}(g))
            \ge |n-g(t)|/\sqrt{1+C_0^2}.
\]
Thus the corresponding exponential of squared distance
integrates against a decaying Gaussian in the base
variables with bound \(C\sigma\). Use \(h\) bounded
below on the finite horizon, the upper bound by a
product of decaying Gaussians for the joint law of
\((X,Y)\), and a sum over the graphs. This proves
(FH3). At \(\lambda=0\) the constants are independent
of the graph speed.

Every \(J_{\pm\rho}\) Hessian contribution \(Q_s\) in
the second graph variation is bounded by the integral
in (FH3) times \(C/\sigma^2\), by (FH2) and the bivariate
normal derivative formulas. This gives a uniform
\(O(1)\) majorant down to \(s=0\). For each fixed \(s>0\),
the smoothed perturbations at \(\lambda=0\) of the
oscillatory speeds converge pointwise to zero and
Gaussian domination gives \(Q_s\to0\), as in (SF8).
Consequently \(\int Q_s\,dw\to0\) by dominated
convergence. The other second graph derivative is the
fixed score pairing with the second strip derivative.
The scores are bounded, and their spatial gradients
are \(O(\sigma^{-1})\) by (SF5) and the quantile
gradient bound on the deformed input. Its absolute
value therefore has an integrable majorant by the
weight hypothesis. These estimates also justify
twice differentiating under the time integral for
each fixed compact graph path.

Use first-order mean-zero oscillatory speeds supported
on the interval of negative averaged normal derivative,
with nonvanishing squared norm. Reflection makes
the first derivative of the averaged value zero there.
The first term in (SF8), now for the averaged score,
is strictly positive uniformly at high frequencies,
and the integrated \(Q_s\) tends to zero. This proves
the local obstruction for the average. The ordinary
stability comparison uses the positive ordinary
normal derivative and the compact face interaction
from (SF8), so it has the claimed opposite sign on
the same perturbation.
