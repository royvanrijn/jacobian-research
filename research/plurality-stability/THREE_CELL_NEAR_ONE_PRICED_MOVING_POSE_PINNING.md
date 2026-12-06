# Translation reserve and price-adjusted compact pinning

Let \(T\) be the regular three-cell simplex centered at the Gaussian
origin. Take the linear score vectors \(c_i\) to be its unit bisectors
divided by \(\sqrt3\), so \(|c_i-c_j|=1\) and
\(\sum_i c_ic_i^{\mathsf T}=I/2\).
Set \(Y_p=T+p\), \(e=\sqrt{2(1-r)}\), \(\sigma=\sqrt{1-r^2}\), and
\(a_0=\sigma/e\). For \(0<e\le10^{-4}\), \(|p|\le10^{-8}\), put
\[
 \beta_i^p=-2\phi(0)\frac{1-r}{\sigma}\,c_i\cdot p .
\]
Use the score-price convention \(U_i-\beta_i^p\). If \(\mu(Z)\)
is the vector of Gaussian masses of a partition, then
\[
 S_r(Y_p)-S_r(T)+2\beta^p\cdot(\mu(T)-\mu(Y_p))
                         \le-10^{-5}e|p|^2 .                \tag{MP1}
\]
In particular a price-adjusted comparison with \(Y_p\), if valid on
the whole candidate, has a strictly positive reserve for the reference
translation. This holds regardless of whether \(Y_p\) itself is balanced.
Near an outgoing \(i,j\) ray of \(Y_p\), its exact reference score at the
tie obeys
\[
 \big| (T_r1_{Y_{p,i}}-T_r1_{Y_{p,j}})(p+s\tau)
                         -(\beta_i^p-\beta_j^p)\big|
 \le 3k|p|e^{-(rs/\sigma)^2/8}
                 +\phi(0)(k|p|)^3/3,\qquad k=(1-r)/\sigma.  \tag{MP2}
\]
In (MP2) \(s\ge0\), \(\tau\) is the corresponding outgoing ray.

## Translation reserve

Put \(q=1_{\{T(X)\ne T(Y)\}}\) as a function of midpoint
\(M\sim N(0,a_0^2 I_2)\) and independent normalized displacement
\(Z\sim N(0,I_2)\), with \(X,Y=M\mp eZ/2\).
Writing \(N(p)=1-S_r(Y_p)\), the translated cut weights the integrand
at \(M\) by \(\phi_{a_0}^{(2)}(M+p)\) in place of
\(\phi_{a_0}^{(2)}(M)\). Rotation by \(120^\circ\) shows
\(\nabla N(0)=0\), and
\[
 D^2S_r(Y_0)=
 \left(\frac{N(0)}{a_0^2}
       -\frac{\mathbb E[|M|^2q]}{2a_0^4}\right)I_2 .
\]
Here \(\mathbb E[|M|^2q]\ge10^{-4}e\). On one ray choose midpoint
tangent in \([1/2,1]\), midpoint normal in \([-e/4,e/4]\),
normalized displacement with \(|Z_n|\in[1/2,3/2]\) and
\(|Z_\tau|\le1\). These pairs cross that outgoing ray.
The displacement event has probability greater than \(.08\),
the planar midpoint density on this rectangle exceeds \(.08\),
the rectangle has area \(e/4\), and \(|M|^2\ge1/4\).
Also \(N(0)\le3\arcsin(e/2)/\pi\) by the three ray crossing bound.
Thus \(N(0)/(2a_0^2)\le 3e/(4\pi a_0^3)\).

The third derivative of the translated cut in any unit direction
has absolute value at most \(1000e\) for \(|p|\le10^{-8}\).
Indeed a differing-label pair lies in the union of three strips
\(|M\cdot n_j|\le e|Z\cdot n_j|/2\).
Each gives a conditional normal integration of mass at most
\(e|Z\cdot n_j|\) under the translated midpoint density.
The third density derivative multiplier is at most
\(2|M+p|^3+6|M+p|\). On the strip bound
\(|M+p|\le |(M+p)\cdot\tau_j|+1+|Z\cdot n_j|\) and integrate
the tangent and displacement moments independently.
The resulting bound is \(126e\) per strip, using
\((u+v+w)^3\le9(u^3+v^3+w^3)\),
\(\mathbb E|Z_n|^4=3\), and
\(\mathbb E|(M+p)\cdot\tau_j|^3\le2\) under the translated density.

The centroid of \(T_i\) is \((3\phi(0)/2)c_i\), and the
second derivative of each translated Gaussian mass has norm at most
two by integrating the normal differentiation polynomial on the whole
plane. Thus
\(\mu_i(T)-\mu_i(Y_p)=(3\phi(0)/2)c_i\cdot p+O(|p|^2)\)
with unit error constant. It follows that
\[
 2\beta^p\cdot(\mu(T)-\mu(Y_p))
   \le-\frac{3e}{4\pi a_0}|p|^2+6e|p|^3 .
\]
The sum of the two leading positive and negative coefficients
using the bound on \(N(0)/(2a_0^2)\) is at most \(e^3\).
Retaining the midpoint second moment saves at least
\(2.5\cdot10^{-5}e|p|^2\). The Taylor error for stability and the
mass error together are at most \(173e|p|^3\).
The stated \(e,p\) guards now prove (MP1).

For (MP2), let \(C(A,N)\) be the centered simplex pair contrast at
conditional standardized tangent and normal means \(A,N\).
The third phase cuts the normal sign by
\(\Phi(A+|u|/\sqrt3)\) at each normal source \(u\); thus
\[
 C(A,N)=2\Phi(N)-1-D(A,N),\qquad
 D(A,N)=\int\operatorname{sgn}(u)\overline\Phi(A+|u|/\sqrt3)
                                        \phi(u-N)\,du.
\]
Both partial derivatives of \(D\) have absolute value at most
\(\exp[-(A_+)^2/2]\), by bounding the Gaussian density or tail in
the integrand. Also \(D(A,0)=0\) by oddness. On the shifted ray
the means are \(A=rs/\sigma-kp\cdot\tau\), \(N=-kp\cdot n_{ij}\).
Use these derivative estimates on the segment from \((rs/\sigma,0)\).
If \(rs/\sigma\ge2k|p|\), the tangent coordinate stays above
\(rs/(2\sigma)\); in the other case the exponential bound on the
right of (MP2) is within a factor two of one. The total displaced
length in the two coordinates is bounded by \(\sqrt2 k|p|\).
Finally
\(|2\Phi(N)-1-2\phi(0)N|\le\phi(0)|N|^3/3\).
This gives (MP2).

## Relative compact comparison with these prices

Recenter noise coordinates at \(p\), so the reference in these
coordinates is the unit-kernel Euclidean tripod \(Y\) at zero,
and \(U=Y\) outside \(B_Q\), \(Q\ge1\). Write \(J=\mathcal J(U)\),
\(m=|\{U\ne Y\}|\), let \(U^{\rm phys}=p+eU\), and take the
true midpoint weight \(W(z)=\exp(-\nu\cdot z-\eta|z|^2)\), with
\(\nu=ep/a_0^2\), \(\eta=e^2/(2a_0^2)\). Normalize the compact
price-adjusted physical deficit by \(e^2\phi_{a_0}^{(2)}(p)\):
\[
 {\cal P}(U)=J_W(U)
   +\frac{2\beta^p\cdot(\mu(U^{\rm phys})-\mu(Y_p))}
                   {e^2\phi_{a_0}^{(2)}(p)} .
\]
Put \(L=Q+T_0/2\), \(A_0=|\nu|L\), \(B_0=\eta L^2\), where
\(T_0\ge1\), and assume \(A_0+B_0\le1/16\). Then
\[
 \begin{split}
 {\cal P}(U)\ \ge{}&\Big[
  \tfrac34-2A_0-1.5\cdot10^8\eta Q^2
  -1.3\cdot10^{11}\eta^3 L^5Q^2-B_0^3/6
  -A_0^2-2A_0B_0-4\cdot10^8 Q^2 e^{-T_0^2/4}
  -2\cdot10^5|\nu|\Big] J\\
 &-2\cdot10^5|\nu|\bigl(1+\log_2(2Q)\bigr)\sqrt{QJ}\\
 &-|\nu|\big[36(A_0+B_0+e^2)+30(Q+1)e^{-T_0^2/4}\big]m .
                                                               \tag{MP3}
 \end{split}
\]
The compact partition has arbitrary topology, no balance constraint
and no graph hypothesis. In particular there is no additive
Gaussian tail term independent of \(p\) and \(J\).

### The occupied part of the positive ray

For each ray, in the unweighted rearrangement of (J11)–(J13),
write \(q_s\) for half the normal width of the spectator,
\(q_Y(s)=\sqrt3(-s)_+\), and let \(W_{\rm sc}(s,t)\) be the
nonnegative scalar calibration slack of (QJ9). Then
\[
       \int_0^\infty\min(q_s,1)\,ds
                           \le2100\sqrt{QJ}+28000J.          \tag{MP4}
\]
For \(s,t\ge0\), \(s-t=\delta\in[1/4,1/2]\), set
\(a=q_t/\sqrt3\), \(b=q_s/\sqrt3\) and \(d=|b-(a-\delta)_+|\).
The comparison is
\[
            \tfrac18\min(b,1)\le a-b+500W_{\rm sc}(s,t).
\]
If \(d\ge\delta/2\ge1/8\), then \(a-b\ge-d\) and the desired
bound follows from \(d\le8\Psi(d)\le(8/(3k_0))W_{\rm sc}\),
where \(k_0>1/32\) is the constant in (QJ9).
If \(d<\delta/2\), \(a\ge\delta\), then \(a-b>\delta/2\).
For \(a<\delta\), one has \(b=d\), so \(a\ge2b\) pays directly;
if \(b\ge1/32\), use \(b\le32\Psi(b)\) and (QJ9).
The remaining case has \(b<1/32\) and \(a<2b<\delta/4\).
Choose normal coordinates \(x\in(0,q_s)\) and
\(y\in(q_t,q_t+\sqrt3\delta/4)\). This rectangle has area
\(3b\delta/4\), lies at normal displacement less than \(1/2\),
and has scalar order slack two. The scalar kernel on it is at
least \(2/20\). Thus \(W_{\rm sc}>b/32\), proving the estimate.
Here \(\Psi(v)=\min(v^2,|v|)\).

Integrate \(s\ge1/2\) and average \(\delta\) on \([1/4,1/2]\).
The linear term telescopes onto \([0,1/2]\); the scalar slack
integral is at most \(J\). Hence for \(f(s)=q_s/\sqrt3\) on
the positive ray, its truncated occupation is at most
\(9\int_0^{1/2} f(s)\,ds+16000J\).
The left-pinned central chain in (QJ13), before combining with
sorting and centering, bounds \(\int_{-M}^M
|q_s-q_Y(s)|/\sqrt3\,ds\le131 M\sqrt{QJ}\) for \(M\ge1\),
using the width energy bound \(11J\).
For \(M>Q\) use the bound at \(Q\).
These estimates imply (MP4).

### Extract and price the linear drift

Let \(w_\eta\) be the common smooth monotone quartic tangent ridge
from (EP3). In direction \(\tau_i\) opposite the spectator's
bisector use the ridge
\[
        w_i(s)=w_\eta(s)-\tfrac23(\nu\cdot\tau_i)c_L(s)
\]
where \(c_L\) is clipping to \([-L,L]\). The sum of the three
infima is at least \(3/4-2A_0\), so all remain nonnegative.
Apply the exact tangent rearrangement (TD2). Its charge for the
common \(w_\eta\) part is unchanged from (EP3). For the affine part,
temporarily before clipping, the calibration bracket for half-width
\(x\ge0\) is \(B_i(x)=-(2/3)(\nu\cdot\tau_i)K(x)\) with \(K\)
as in (EP3). Subtract its constant
\(B_i^\infty=-(2/3)(\nu\cdot\tau_i)K_\infty
 =2\phi(0)\nu\cdot c_i\).
The summed constant term is
\(\sum_i B_i^\infty\int(1_{U_i}-1_{Y_i})\,dz\)
by preservation of the ordinary spectator width. The error
from clipping the affine term is bounded by
\(9|\nu|e^{-T_0^2/4}m\): in each calibration integral where
\(|s|\le Q\), clipping can change a translated tangent argument
only when \(|z|>T_0\); the difference is at most \(|z|/2\)
and \(\mathbb E|Z|\exp(|Z|^2/4)<4\). Sum the three bounds
with the coefficient \(2/3\) and the bracket factor two.

The remaining integrated bracket uses
\(\int_{\min(q_s,q_Y)}^{\max(q_s,q_Y)}(K_\infty-K(x))\,dx\).
On \(s\ge0\) this is bounded by \(\min(q_s,1)\), since
\(\int_0^\infty (K_\infty-K(x))dx\le3\phi(0)/4<1\).
On \(s<0\), \(q_s\ge q_Y/2\), it is bounded by
\(\exp(-s^2/2)|q_s-q_Y|\), because \(K'(x)\le\phi(2x/\sqrt3)\).
Integrate over the unit tangent intervals using the same central chain
bound as above and \(\sum_{n\ge0}(n+1)e^{-n^2/2}<10\);
this costs less than \(2300\sqrt{QJ}\).
On \(s\in[-1,0]\) with \(q_s<q_Y/2\), bound by
\(|q_s-q_Y|\), costing at most \(230\sqrt{QJ}\).
On each negative dyadic interval of absolute coordinates
\([D,2D]\), \(D\ge1\), the region \(q_s<q_Y/2\) has measure
at most \(524\sqrt{QJ}\), since
\(|q_s-q_Y|\ge\sqrt3 D/2\) there. Charge each such region by
the uniform bound one on the normal integral.
Summing only intervals meeting \([-Q,0]\), then using (MP4),
gives the bracket bound
\(2\cdot10^5|\nu|[(1+\log_2(2Q))\sqrt{QJ}+J]\)
after the three orientations and their factors.

Adding the true price term leaves at most
\(4|\nu|(A_0+B_0+e^2)m\) of the summed constant term.
Indeed the normalizing physical mass factor on \(B_Q\) is
\[
 \phi_1^{(2)}(p+ez)/\phi_{a_0}^{(2)}(p)
  =a_0^2\exp[e^2 |p|^2/(8a_0^2)-e p\cdot z-e^2|z|^2/2].
\]
The translating price coefficient is
\(-2\phi(0)e\,c_i\cdot p/a_0\) before that factor.
Compare to \(2\phi(0)\nu\cdot c_i\), using
\(|a_0^{-2}-a_0|\le e^2\), the exponent bound
\(A_0+B_0+e^2/4\) and \(|e^u-1|\le2|u|\) there.
For a transfer compare the two price coefficients directly,
using \(|c_i-c_j|=1\).

### Weighted remainder with no absolute truncation loss

Use the centered residual \(C\) of (EP1), projected onto \(B_L\).
It adds the same relative
\(1.3\cdot10^{11}\eta^3L^5Q^2+B_0^3/6\) loss.
For the remainder of the displaced weight take
\[
 F(z)=e^{-\eta|z|^2-\nu\cdot z}-e^{-\eta|z|^2}+\nu\cdot z
 \quad (|z|\le L)
\]
and extend by radial projection. The bounds
\(\|F\|_\infty\le A_0^2+2A_0B_0\) and
\(\operatorname{Lip}(F)\le8|\nu|(A_0+B_0)\)
follow by differentiating the exponential or expanding its
product. Apply the first line of (EP2) after adding the
supremum bound as a constant.

The reconstructed weight now agrees with the true weight
throughout \(B_L\). Its reconstruction error therefore has
zero transfer-quadratic contribution: both relevant endpoints of
that term belong to \(B_Q\) and so does their midpoint.
For the centered reconstruction error, the weight is invariant
under the tripod reflections, with global supremum bound three
and Lipschitz bound two. Its convolved pair score vanishes on the
pair line by reflection. On \(B_Q\) its derivative in the
observation is at most
\(\int_{|z|>T_0}(3|z|+1)G(z)dz\le15e^{-T_0^2/4}\),
since both the residual and its derivative vanish for midpoints
inside \(B_L\). Differentiating the Gaussian and midpoint factor
gives the displayed two terms. The segment to the orthogonal pair
projection remains in \(B_Q\), so multiply by the normal distance to
that line. This charges at most \(4\cdot10^8Q^2e^{-T_0^2/4}J\)
using (RC3).

The noncentered reconstruction error outside \(B_L\) has magnitude
at most \(5|\nu||z_{\rm mid}|\). Indeed the true weight difference
from the centered one is at most that displacement times
\(|\nu|\exp(|\nu||z_{\rm mid}|-\eta|z_{\rm mid}|^2)
\le2|\nu||z_{\rm mid}|\). Add the clipped affine and projected
\(F\) bounds, using \(|z_{\rm mid}|\ge L\).
For observations in \(B_Q\) integrate over \(|z|>T_0\), with
\(|z_{\rm mid}|\le Q+|z|/2\). Including the two linear score
factors charges at most \(20|\nu|(Q+1)e^{-T_0^2/4}m\).
Add the preceding affine clipping estimate. All contributions
give (MP3).

## Use and remaining scope

By (QJ6), \(m\le3000 Q^{3/2}\sqrt J\).
The linear terms in (MP3) can use any fixed fraction of the
translation reserve in (MP1), which in these noise-normalized
units is at least \(10^{-5}|p|^2/e\).
Young's inequality then puts an additional relative cost in \(J\)
of order
\[
 O\!\left(e^3 Q(1+\log(2Q))^2
          +e^3 Q^3\big[(A_0+B_0+e^2)^2
                  +(Q+1)^2e^{-T_0^2/2}\big]\right).
\]
For example, with \(Q=O(e^{-2/3})\),
\(|p|=O(e^{1/3})\) and \(T_0\) on the order of
\(\sqrt{8\log(1/e)}\), all these costs vanish as \(e\to0\)
for fixed implied constants. The relative coefficients in (MP3)
then tend to \(3/4\). This estimate treats arbitrary compact cores
about the fitted pose and keeps a positive centered translation
reserve available. For a full proof one still needs the exterior
relative comparison in the same prices and the seam estimates
through a region described by the actual maximizing geometry.

[Exact Gaussian pinning and tangent ridges](THREE_CELL_NEAR_ONE_EXACT_GAUSSIAN_PINNING.md)
· [Relative midpoint curvature](THREE_CELL_NEAR_ONE_RELATIVE_CURVATURE.md)
· [Euclidean tripod coercivity](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md)
· [Thin-exterior propagation](THREE_CELL_THIN_EXTERIOR_PROPAGATION.md)
· [Centered taper obstruction](THREE_CELL_NEAR_ONE_RELATIVE_GAUSSIAN_TAPER.md).

## A priced comparison on one shifted binary ray

Let \(9/10\le r<1\), \(\sigma=\sqrt{1-r^2}\), \(k=(1-r)/\sigma\).
Use physical Gaussian tangent and normal coordinates \(s,u\) based at
the Gaussian origin. Fix \(0<\lambda\le1/5\) and a reference normal
threshold \(a\in[-\lambda,\lambda]\). The signed column mass is a
function \(m(s)\), zero for \(s<b\) with \(b>0\). Define the threshold
\(g_a(s)\) from
\[
  \gamma_1((g_a(s),\infty))-\gamma_1((a,\infty))=m(s),
\]
and similarly \(g_0(s)\) from reference threshold zero. Assume both
\(g_a(s),g_0(s)\in[-\lambda,\lambda]\).
Write \(f_a(s,u)=1_{\{u>g_a(s)\}}\), \(H_a=1_{\{u>a\}}\),
\(d_a=f_a-H_a\).
Use the one-label price-adjusted deficit
\[
 D_a(m)=
 \langle H_a,T_rH_a\rangle-\langle f_a,T_rf_a\rangle
                +2\Phi(-ka)\int m\,d\gamma_1 .
\]
Then with \(\zeta=\exp[-(1+r)^2 b^2/(2\sigma^2)]\),
\[
 \begin{split}
 D_a(m)&\ge (1-12\lambda|a|)D_0(m)
                           -17k\lambda|a|\,\|m\|_2^2,\\
 D_0(m)&\ge -1.1\,\zeta\|m\|_2^2/\sigma .                   \tag{MR1}
 \end{split}
\]
Here the halfspace improvement over an unbalanced translated
reference is accounted by its exact normal ray price. This is a
binary planar graph comparison, with no slope or signed-profile
mean or moment hypothesis. Stability for both binary labels has
twice the corresponding priced deficit.

### Normal kinetic and diagonal under the shift

As in (XS16), split the ray deficit into
\[
 D_a(m)=\int G_a(m(s))\,d\gamma_1(s)
 +\tfrac12\iint p_r(s,t)
       \langle d_{a,s}-d_{a,t},T_r(d_{a,s}-d_{a,t})\rangle
       \,ds\,dt.
\]
Here \(p_r\) is the joint standard normal tangent density and
\(G_a(m)\) is the one-dimensional price-adjusted halfspace deficit
between thresholds \(a\) and \(g_a(m)\). This identity follows by
subtracting the same-fiber quadratic forms from the cross quadratic
form and using the stationary tangent marginal. The difference
of two threshold defects is a signed interval indicator.

The shifted normal coordinate map
\[
             F_a(x)=\Phi^{-1}(\Phi(x)+\Phi(a)-1/2)
\]
sends the centered threshold interval to the shifted threshold
interval and transports Gaussian measure exactly on that interval.
All intervening thresholds are in \([-\lambda,\lambda]\).
Here \(|F_a(x)-x|\le2|a|\) by the density bound, and
\(|\log F_a'(x)|\le2\lambda |a|\).
In midpoint and difference coordinates the relative normal
Mehler exponent is
\[
 \frac{r}{4(1+r)}(x+y)^2-\frac{r}{4(1-r)}(x-y)^2.
\]
The shifted exponent is bounded below by the original minus
\(4\lambda|a|+(5/2)\lambda|a|(x-y)^2/\sigma^2\).
Use the exponent bound for \(F_a'\) on the segment from \(x\) to \(y\),
and \(e^{4\lambda|a|}-1\le5\lambda|a|\)
for \(\lambda|a|\le1/25\).
On any centered interval square inside the normal bounds, the mean
of \((x-y)^2/\sigma^2\) against the original kernel and Gaussian
weights is less than three. In fact the midpoint Gaussian factor
times the two marginal densities has max-to-min ratio less than
two on the square. For the remaining displacement density the
interval supplies the triangular weight \((|I|-|x-y|)_+\), which
decreases with \(|x-y|\). This weight cannot increase the second
moment against the Gaussian factor
\(\exp[-r(1+r)(x-y)^2/(4\sigma^2)]\).
Its untruncated second moment of \((x-y)/\sigma\) is at most \(2/1.71\).
The estimate \(e^{-u}\ge1-u\) now gives a lower bound
\(1-12\lambda|a|\) times the centered kinetic square, uniformly
on each mass interval.

For the diagonal, the second derivative of the halfspace stability
as a function of its mass \(v\) is
\[
 S_r(H_v)''=2k\phi(k g)/\phi(g)
           =2k\exp[(1-k^2)g^2/2],\qquad g=\Phi^{-1}(1-v).
\]
Subtract its linearization at the reference mass. Thus
\(|G_0(m)|\le1.1 k m^2\) and
\(|G_a(m)-G_0(m)|\le3k\lambda|a|m^2\).
For the latter use \(|g_a^2-g_0^2|\le4\lambda|a|\)
throughout the mass segment. The diagonal comparison and kinetic
comparison give the first line of (MR1).

### Centered odd extension

Extend the centered binary graph from the positive tangent
halfline by \(f(-s,-u)=1-f(s,u)\) for \(s>0\).
This gives an ordinary balanced binary partition of the plane.
The reference halfspace through the origin is likewise invariant
under the odd extension. Borell's inequality at mass \(1/2\)
gives nonnegative deficit for the extension.
The linear score term there is twice the original centered
linear term. The within-halfline transfer quadratic terms
are twice the original quadratic term. The remaining cross term
has magnitude at most
\(2\cdot1.1\,\zeta\|m\|_2^2/\sigma\):
the reflected tangential kernel on \(s,t\ge b\) has Schur
norm at most \(\zeta\), and the normal kernel on the bounded
threshold intervals has maximum at most \(1.1/\sigma\).
Divide this cross loss by two to obtain the second line of (MR1).
This uses the ordinary equal-mass Gaussian halfspace inequality.


### Scope of the bounded-normal condition

The relative kinetic bound cannot hold uniformly in unbounded normal
height by this proof or as a standalone interval-kernel comparison.
Fix any \(a>0\). For \(x\to-\infty\), the Gaussian mass shift
\(F_a(x)\) tends to the finite number \(\Phi^{-1}(\Phi(a)-1/2)\).
The centered Mehler kernel on the diagonal grows as
\(\sigma^{-1}\exp(r x^2/(1+r))\), while the shifted diagonal tends
to a finite value. Hence the ratio tends to zero. Taking successively
short mass intervals around such \(x\) gives the same failure for
the ratio of the two interval kinetic integrals. This obstruction concerns the interval-kernel comparison.

### Use the tripod prices on a bounded exterior ray

Tag the positive normal side with \(i\), so its physical threshold is
\(a=(c_i-c_j)\cdot p\). Let \(D_a^\beta\) be the two-label deficit
with the same prices \(\beta^p\) as in (MP1). The complementary
label contributes an exact linear mass term:
\[
 D_a^\beta
   =2D_a(m)
     +2\bigl[1+\beta_i^p-\beta_j^p-2\Phi(-ka)\bigr]\int m\,d\gamma_1 .
\]
The bracket has absolute value at most
\(\phi(0)(k|a|)^3/3\), by the Taylor bound used in (MP2).
Consequently (MR1) implies
\[
 D_a^\beta \ \ge\
 -\bigl(2.2\zeta/\sigma+34k\lambda|a|\bigr)\|m\|_2^2
 -\tfrac23\phi(0)(k|a|)^3\|m\|_2.                         \tag{MR2}
\]
In the range of (MP1), take \(b\) so that
\(\zeta\le10^{-8}e\sigma\). Whenever \(\|m\|_2^2\le |p|^2\),
(MR2) is at least \(-10^{-7}e|p|^2\), using
\(k\le e,\lambda\le1/5\) and \(|a|\le|p|\le10^{-8}\).
Thus each ideal binary ray in this regime costs at most one percent
of the translation reserve. Application to an actual partition
requires the signed seam and spectator interaction estimates between
these ray comparisons and the compact tripod core. It also requires
an exterior height bound or a different comparison on the unbounded
normal tail. In the complementary range with \(\|m\|_2^2\) large
compared with \(|p|^2\), the nonzero shifted means are small relative
to the signed profile norm. The centered spectral method (XS24)
suggests a way to use this fact, while (MR2) by itself does not
give the needed high-profile estimate.
