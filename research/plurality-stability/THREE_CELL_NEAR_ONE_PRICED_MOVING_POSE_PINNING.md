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

## Shift a binary ray without a normal height bound

Retain \(d_0=1-r\), \(e=\sqrt{2d_0}\), \(\sigma=\sqrt{1-r^2}\),
and \(k=d_0/\sigma\). Use physical tangent and normal coordinates
\(s,u\) based at the Gaussian origin. Let \(9/10\le r<1\), let
\(k\le10^{-4}\), take \(|a|\le1/100\), and let \(h(s)=0\) for \(s<b\),
where \(b>0\). The profile \(h\) can be measurable and take values in
the extended real line. Compare \(f_a(s,u)=1_{\{u>a+h(s)\}}\)
with \(H_a=1_{\{u>a\}}\) using the exact halfspace price in (MR1).
Define
\[
 m_a(s)=-\int_0^{h(s)}\phi(a+x)\,dx,\qquad
 m_0(s)=-\int_0^{h(s)}\phi(x)\,dx,\qquad M=\|m_0\|_2^2 .
\]
Let \(L\ge2\), \(\tau_L=2\Phi(-L)\),
\(\zeta=\exp[-(1+r)^2 b^2/(2\sigma^2)]\), and
\(\theta=\exp[-(2|a|L+a^2)/(1+r)]\). Then
\[
 \begin{split}
 e^{-2|a|}|m_0|&\le |m_a|\le e^{2|a|}|m_0|,\\
 D_0(m_0)&\ge-\zeta M/\sigma,\\
 D_a(m_a)&\ge\theta D_0(m_0)
       -\big[k|a|(6+2L)+10\tau_L\big]M .                     \tag{MR3}
 \end{split}
\]
The bound also applies to an ordinary binary ray with the same
fiber masses, upon forming \(h\) by upper-halfline sorting. This
uses ordinary one-dimensional two-set Borell on each pair of
normal fibers. These replacements keep the price term and the
reference fixed and can only increase the candidate stability.

For the first line differentiate the anchored integral in \(a\).
If \(|h|\le1\), the logarithmic derivative has magnitude at most
\(1.01\). Otherwise the derivative numerator is bounded by
\(\int_{-.01}^\infty |t|\phi(t)\,dt<.4\) after reflection if
needed, while the denominator is at least \(\phi(1.01)>.23\).
The resulting logarithmic derivative bound of two is uniform
in \(h\), including the infinite endpoints.

For the second line, extend the centered binary graph as in
(MR1) by \(f_0(-s,-u)=1-f_0(s,u)\) for \(s>0\). Ordinary
balanced Borell gives \(D_0\) at least the interaction of its
two opposite tangent halves, where the normal transfer on the
other half is \(-d_t(-u)\) for \(d_t(u)=f_0(t,u)-1_{\{u>0\}}\).
This interaction has a negative contribution only when the two
signed masses have the same sign. The normal intervals in that
contribution lie on opposite sides of zero. On their product
the Gaussian-relative normal Mehler kernel is at most \(1/\sigma\),
since its exponent has the sign of
\(2r u v-r^2(u^2+v^2)\le0\). The other contribution is
nonnegative. The reflected tangent kernel on \(s,t\ge b\) has
Schur norm at most \(\zeta\), by the conditional Gaussian tail
at \(-b\). This proves the claimed all-height centered comparison.

To transfer the kinetic term, write \(K_a(h)\) for its expression
\[
 K_a(h)=\frac12\iint p_r(s,t)
       \Pr(X,Y\in a+I(s,t))\,ds\,dt ,
\]
where \(I(s,t)\) is the interval between \(h(s)\) and \(h(t)\),
and \((X,Y)\) are scalar standard Gaussians of correlation \(r\).
This formula follows from the same-fiber decomposition in (MR1).
On the square \([-L,L]^2\) the translated joint density relative to
the centered joint density is
\(\exp[-(a(x+y)+a^2)/(1+r)]\ge\theta\).
Replacing \(I\) by \(I\cap[-L,L]\) in the centered integral costs
at most \(2\tau_L\) per affected pair. Such pairs have at least
one endpoint with \(|h|>L\), where \(|m_0|\ge\Phi(L)-1/2>.47\).
Both tangent marginals are standard Gaussian. Including the
factor \(1/2\) in \(K_a\), the total loss before multiplication by
\(\theta\) is at most \(2\tau_L M/.47^2<10\tau_L M\).

The negative diagonal term of the sorted deficit is
\[
 A_a(h)=2\int_0^h\phi(a+x)
                 [\Phi(-ka)-\Phi(-k(a+x))]\,dx .
\]
For \(H=|h|\), differentiating in \(a\) at fixed \(h\) costs at
most
\[
 2k\phi(0)\int_0^H x|a\pm x|\phi(a\pm x)\,dx
   +2k^2\phi(1)\int_0^H x\phi(a\pm x)\,dx .
\]
For \(H\le1\), use \(|a\pm x|\le1.01\), \(\phi\le.4\),
and \(|m_0|\ge\phi(1)H>.24H\). For \(H\ge1\), the respective
integrals are at most \(.52\) and \(.42\), by integrating
\((|t|+.01)|t|\phi(t)\) and \((|t|+.01)\phi(t)\) on
\([-.01,\infty)\) after reflection if needed. Here
\(|m_0|\ge\Phi(1)-1/2>.33\). Both bounds give
\(|A_a(h)-A_0(h)|\le6k|a|m_0^2\).
The centered all-height diagonal bound (XS14) gives
\(A_0(h)\le (4/\pi)k m_0^2\). Since
\(1-\theta\le (2|a|L+a^2)/(1+r)\le1.06|a|L\), the loss in
splitting off \(\theta A_0\) is at most \(2k|a|L m_0^2\).
These estimates prove (MR3). One may replace \(\theta\) by a
common lower bound for several shifts by applying the kinetic
estimate first, and repeating the bound for \(1-\theta\) with the
largest shift.

## An overlapping comparison for three binary self terms

Let \(0<e\le10^{-45}\), \(|p|\le e^{1/3}\), and take three binary
rays with the same cyclic directions as \(T+p\). In the above
physical coordinates their normal offsets \(a_j\) satisfy
\(|a_j|\le |p|\). Suppose the exterior transfers are supported
in \(s\ge b\) on their respective rays, with
\(3\sigma\le b\le1\), and exactly the two incident labels in
each ray. Assume the three transfer domains are disjoint.
Put \(M_\circ=\sum_j\|m_{0,j}\|_2^2\), with \(h_j\) defined by
normal sorting and translation as above. Write
\[
 L_a(B)=-\langle 1_B-1_{H_a},
                   2T_r1_{H_a}-2\Phi(-ka)\rangle .
\]
The inner product here can mean a fiber or the full binary ray.
In both cases the factors on changing points have opposite signs,
so \(L_a\ge0\). Let \(L_{a,\mathrm{out}}=\sum_jL_{a_j}(B_j)\)
for the three original, possibly unsorted, binary rays.
Assume the scalar separation guards
\[
 576e^{-b^2/(6e^2)}\le d_0/20,\qquad
 \zeta\le10^{-11}e\sigma .
\]
For each ray denote by \({\cal D}^{\beta}_j\) its two-label
deficit with the tripod prices in (MP1), with binary reference
\(H_{a_j}\). The following two branches concern their **self terms**.
Neither includes interactions of distinct rays, the true tripod
spectator difference, or interactions with the compact core.

If \(M_\circ\le12000|p|^2\), there is no amplitude, slope or
finite-normal-height requirement. The sum of the three priced
binary deficits satisfies
\[
       \sum_j{\cal D}^\beta_j\ge
             2\cdot10^{-11}d_0 L_{a,\mathrm{out}}-10^{-6}e|p|^2 .
                                                                  \tag{MR4}
\]
Take \(L=\sqrt{2\log(10^{12}/e)}\). Then
\(\tau_L\le10^{-12}e\), \(k\le e\), and
\(|p|(6+2L)<4\cdot10^{-14}\). For the last bound, writing
\(t=\log(1/e)\), the function
\(e^{-t/3}(6+2\sqrt{2(12\log 10+t)})\) decreases on the
given range, so evaluate it at \(45\log 10\).
By (MR3), the coefficient lost on each scalar ray is at most
\(2.01\cdot10^{-11}e\). Mix a fraction \(10^{-11}\) of the
tangent Schur bound
\(\sum_jD_{a_j}\ge d_0 L_{a,\mathrm{out}}-1.3kM_\circ\),
proved in the high-branch argument below. This keeps a positive
regret reserve while losing at most \(3.31\cdot10^{-11}e\) per unit
\(M_\circ\). Passing to binary deficits doubles this loss. The
price difference formula of (MR2) adds at most
\(\tfrac23\phi(0)k^3|p|^3 e^{2|p|}\sqrt{3M_\circ}\)
in total, so the two losses together are below the stated
allowance. This costs at most one tenth of the translation
reserve (MP1).

For the high branch, assume that the full partition is Gaussian
balanced and centered in the centroid rotation gauge about
\(T\), and differs from \(T+p\) only in these rays and a core
supported in \(|x|\le1\). Let \(\eta\) be the Gaussian measure
of the core defect. Assume the finite-tangent height guard
\[
 D=1+\sqrt{2\log(10^6/d_0)},\qquad R_0=10^6,\qquad
     |h_j(s)|\le 1/(16D)\quad (b\le s\le 2R_0).
\]
There is no normal bound for \(s>2R_0\). If \(M_\circ\ge10000|p|^2\),
then
\[
 \sum_j{\cal D}^\beta_j\ge
          \frac{2d_0}{5}L_{a,\mathrm{out}}
          +\frac{k}{100}M_\circ-300k\eta^2 .                 \tag{MR5}
\]
In particular the two scalar regimes overlap.

Here are the changes in the proof of (XS24) needed for (MR5).
Let \(P_j^a=\int m_{a,j}\,d\gamma_1\) and
\(P_j^0=\int m_{0,j}\,d\gamma_1\), and let \(B=|p|^2+\eta^2\).
By (MR3),
\(\sum_j\|m_{a,j}-m_{0,j}\|_2^2\le9|p|^2M_\circ\).
The shifted label marginals satisfy
\(|\mu(T+p)-\mu(T)|\le |p|\). Indeed their derivative in a unit
direction is the label vector with entries
\(-\int (v\cdot x)1_{(T+p)_i}\,d\gamma_2(x)\), whose norm is
at most one by Cauchy--Schwarz on the three disjoint sets.
Balance and the three-cycle incidence matrix therefore give
\[
 \sum_j(P_j^a-\overline P^a)^2\le
                          (|p|+\sqrt2\eta)^2/3.
\]
Also \(|\sum_j\langle s,m_{a,j}\rangle|\le\eta+1.4|p|\)
by the rotation gauge. The core integrand is bounded by one,
since \(|x|\le1\) and \(|c_i-c_j|=1\). The translation error
comes from the derivative of
\(\sum_i\int Jc_i\cdot x\,1_{(T+p)_i}(x)\,d\gamma_2(x)\)
in a unit direction. After changing variables it is bounded
by \((1+\sqrt2)/\sqrt3<1.4\). Using the profile difference bound
and \(\int_0^\infty s^2d\gamma_1=1/2\), these show that
\[
 \begin{split}
 \sum_j(P_j^0-\overline P^0)^2
    &\le \tfrac43|p|^2+\tfrac83\eta^2+9|p|^2M_\circ,\\
 \big|\sum_j\langle s,m_{0,j}\rangle\big|^2
    &\le 6|p|^2+3\eta^2+41|p|^2M_\circ.
 \end{split}
\]
The first Cauchy--Schwarz line of (XS9), which holds with the
displayed actual squared moments before applying balance, now gives
\[
     2\sum_j|\langle s,m_{0,j}\rangle|^2
                                    \le .4M_\circ+42 B .
\]
Here the extra \(155|p|^2M_\circ\) is covered by the gap between
\(.4\) and \((11/10)(1-2/\pi)\).
After the (XS20) cutoff, (XS22) therefore holds with \(84B\)
in place of \(22\eta^2\). The same bounded-height condition
on the centered profiles \(h_j\) gives the resolvent increment
guard in (XS25). The other estimates in (XS20)–(XS26) are
unchanged, with no bound on \(h_j\) for \(s>2R_0\).
The increase in the scalar core allowance is exactly the
replacement of the coefficient of \(\eta^2\) in the dual square.
The new allowance is bounded by
\((9/10)(19/20)(8/5)^2\cdot84\, k B<185 k B\).
Consequently the pre-mixing scalar estimate in the proof of
(XS24) is
\(\sum_jD_0(m_{0,j})\ge .37kM_\circ-185kB\).

Apply (MR3) with the common value
\(\theta=\exp[-(2|p|L+|p|^2)/(1+r)]\) and the above \(L\).
The resulting scalar shifted bound is at least
\(.36kM_\circ-185kB\). The independent tangent Schur test
(XS2), with norm at most \(r\), gives
\(\sum_jD_{a_j}\ge d_0 L_{a,\mathrm{out}}-1.3kM_\circ\).
For this, the normal bound for arbitrary fibers follows by
one-dimensional Borell at fixed mass, and
\(A_{a_j}\le(4/\pi+6|p|)k m_{0,j}^2\).
Use four fifths of the shifted bound and one fifth of the Schur
bound. This gives
\(d_0 L_{a,\mathrm{out}}/5+.025kM_\circ-150kB\).
Absorb \(150k|p|^2\) using \(M_\circ\ge10000|p|^2\),
then double the scalar estimate. The difference between the
halfspace prices and the tripod prices is again bounded by
\(\tfrac23\phi(0)k^3 |p|^3 e^{2|p|}\sqrt{3M_\circ}\).
Since \(\sqrt{M_\circ}\ge100|p|\), it costs less than
\(.01kM_\circ\), including the case \(p=0\). This proves (MR5).

If the core fits in the compact comparison (MP3), then
\(\eta\le e^2 m/(2\pi)\), where \(m\) is its noise-coordinate
defect area. Its (MR5) debit is bounded by \(O(e^5 Q^3 J)\)
using the Euclidean coercivity of (QJ6), hence is relatively
small at \(Q=O(e^{-2/3})\). The limiting issues are the
finite-tangent height entry for actual maximizers, and the
relative spectator and seam estimates needed to use these binary
self terms in the actual tripod deficit.

## Assemble a shifted core and three separated rays

Retain \(d_0=1-r\), \(e=\sqrt{2d_0}\) and the prices of (MP1). Use
\(0<e\le10^{-60}\), a fitted apex \(|p|\le e^{1/3}\), and a
core radius \(Q\in[1,e^{-2/3}]\) in noise coordinates about \(p\).
Write \(b_{\rm out}=4e^{1/3}\). Suppose an ordinary Gaussian-balanced
partition \(A\) differs from \(T+p\) only in \(B_{eQ}(p)\) and the
three cones
\[
  x=p+s\tau_j+u n_j,\qquad s\ge b_{\rm out},\quad |u|\le s/8,
\]
with only the two incident labels allowed to transfer in each cone.
For each ray its actual signed normal mass is computed in the
Gaussian coordinates based at the origin. Let \(M_\circ\) be as in
(MR4), using the mass-matching sorted thresholds at the translated
halfplanes. Suppose either \(M_\circ\le12000|p|^2\), or
\(M_\circ\ge10000|p|^2\) and the finite-tangent threshold and
centroid rotation hypotheses of (MR5) hold.

Define \(J_{\rm in}\) as the Euclidean cut deficit of the pinned
core in coordinates \(z=(x-p)/e\), where the candidate is restored
to the reference outside the core. Put
\(J_{\rm ph}=e^2\phi_{a_0}^{(2)}(p)J_{\rm in}\) and
\(L_{\rm out}=L_{a,\mathrm{out}}\) with the exact halfspace prices
used in (MR4). Then
\[
 S_r(T)-S_r(A)
 \ \ge\ 8\cdot10^{-6}e|p|^2+\tfrac25 J_{\rm ph}
                          +10^{-11}d_0 L_{\rm out}.            \tag{MG1}
\]
The right side vanishes only for the centered simplex almost
everywhere. The thresholds after sorting have no height
restriction in the low-profile case or beyond the finite tangent
window in the high-profile case. The separated supports and the
incident labels are hypotheses.

### The compact and binary margins

For any candidate \(V\) define the deficit from \(T+p\) with the
prices \(\beta^p\) by
\[
 {\cal D}^\beta(V)=S_r(T+p)-S_r(V)
        +2\beta^p\cdot(\mu(V)-\mu(T+p)).
\]
For \(A\) the price term combines exactly with (MP1) since
\(\mu(A)=\mu(T)\).

For the core use (MP3) with \(T_0=4\sqrt{\log(1/e)}\).
Then \(L\le2e^{-2/3}\), \(A_0+B_0\le8e^{2/3}\), and the
coefficient on \(J_{\rm in}\) in (MP3) exceeds \(3/4-1/100\).
For instance the quartic and tail terms there are at most
\(4.16\cdot10^{12}e^{4/3}\) and \(4\cdot10^8 e^{8/3}\),
respectively. The two linear terms together cost at most
\(3\cdot10^6 e^{7/12}|p|\sqrt{J_{\rm in}}\). Indeed
\(|\nu|\le2e|p|\), \(1+\log_2(2Q)\le e^{-1/12}\), the
coefficient in square brackets multiplying \(|\nu|m\) is at
most \(400e^{2/3}\), and \(m\le3000e^{-1}\sqrt{J_{\rm in}}\)
by (QJ6). Young's inequality costs \(J_{\rm in}/8\) and
\(1.8\cdot10^{13}e^{7/6}|p|^2\) in the normalized units.
Since \(e^2\phi_{a_0}^{(2)}(p)\le e^2\), this proves
\[
 {\cal D}^\beta(A_{\rm in})\ge\tfrac12J_{\rm ph}-10^{-7}e|p|^2 .
\]
The absolute physical tangents in the exterior are at least
\(b=b_{\rm out}-|p|\ge3e^{1/3}\), giving both separation
guards of (MR4)–(MR5) and \(3\sigma\le b\le1\). These
inequalities concern the lower start of the tangent supports.
Those bounds give, with \(\mu=10^{-11}\) and \(\eta_{\rm in}\)
the Gaussian core defect mass,
\[
 \sum_j{\cal D}_j^\beta\ge 2\mu d_0L_{\rm out}
                             -10^{-6}e|p|^2-300k\eta_{\rm in}^2 .
\]
The last debit is at most \(7\cdot10^7 e J_{\rm ph}\).
Indeed \(\eta_{\rm in}\le e^2m/(2\pi)\), \(k\le e\),
\(m\le3000Q^{3/2}\sqrt{J_{\rm in}}\), and
\(\phi_{a_0}^{(2)}(p)>1/10\). This debit costs at most
\(J_{\rm ph}/100\).

### Spectator error in the original assignment

In ray coordinates relative to \(p\), let
\(a_j=n_j\cdot p\) be the absolute threshold of its halfplane.
The tripod contrast versus the binary contrast differs by
\(D(A_0',N)\) from (MP2), with
\[
 A_0'=(rs-(1-r)\tau_j\cdot p)/\sigma,\qquad
 N=ru/\sigma-k a_j .
\]
Here \(A_0'\ge b_{\rm out}/(2e)\). Differentiating the formula
for \(D\) in \(N\) and using oddness at \(N=0\) gives
\[
 |D(A_0',N)|\le \overline\Phi(A_0')\min(1,|N|)
       \le \delta_b[\,2\min(1,|u|/e)+e|p|\,],
       \qquad \delta_b=\exp[-b_{\rm out}^2/(8e^2)] .
\]
The absolute binary score after its exact halfspace price is
\(2|\Phi(ru/\sigma-ka_j)-\Phi(-ka_j)|\), at least
\(\min(1,|u|/e)/3\). Integrate its derivative up to
\(\min(1,|u|/e)\) in units of \(e\), using
\(re/\sigma\ge.9\) and the Gaussian density on that interval.
Also the Gaussian measure of \(|u|\le e\delta\) is at most
\(\delta\) for \(0\le\delta\le1\), since the normal density
is bounded by \(\phi(0)\). Consequently, if \(D_j\) is the
actual transfer set on ray \(j\), then
\(\gamma_2(D_j)^2\le6L_{a_j}(B_j)\), by integrating the layer
bound for \(\min(1,|u|/e)\). The full deficit carries twice
the contrast error, so the spectator cost is at most
\[
 12\delta_b L_{\rm out}+9\delta_b e|p|\sqrt{L_{\rm out}}
       \le \tfrac12\mu d_0 L_{\rm out}+10^{-7}e|p|^2.
\]
Use \(12\delta_b\le\mu d_0/4\) and Young's inequality on the
second term, for which the price loss is at most
\(162\delta_b^2|p|^2/\mu\). This comparison already keeps
the same tripod price in both deficits.

### Relative cross terms in the fitted pose

In \(z=(x-p)/e\) coordinates the joint density of the two
observations, in agreement integrals, is
\[
 e^2 C_e\,w_p(z)w_p(y)\phi_{b_0}^{(2)}(z-y),\qquad
 C_e=(2\pi r)^{-1},\quad b_0=a_0/\sqrt r,\quad
 w_p(z)=\exp[-|p+ez|^2/(4a_0^2)] .
\]
This follows by completing the square exactly as in (WG2).
For any subset \(D\) of the transfer set in these coordinates,
put \(\mathscr R_D=\int_D w_p^2\min(1,v)\), where \(v\) is the
absolute normal depth to the reference line of the label pair
being transferred. The scalar Gaussian energy of \(w_p1_D\)
at scale \(\sqrt2 b_0\) is at most \(12\mathscr R_D\).
To see this split the six ordered transfers into depths \(v\le1\)
and \(v>1\). The thick terms follow by the convolution norm one.
For a thin fiber the ratio of \(w_p\) to its value on the
reference line lies between \(\exp(-.01)\) and \(\exp(.01)\)
independently of the tangent coordinate. The square of its
weighted fiber mass is at most \(3\int v w_p^2 1_D\) on the
fiber, using \((\int 1_F)^2\le2\int_F v\). Bound the normal
density by \(1/3\), then use the tangent convolution norm one.
Cauchy--Schwarz in the positive scalar convolution form
combines at most twelve terms. On pairs separated by physical
distance \(d\), comparison of the two Gaussian densities
and a second application of Cauchy--Schwarz give
\[
 |\langle d_D,T_rd_E\rangle|
 \le 48\exp[-d^2/(6e^2)]\sqrt{(e^2C_e\mathscr R_D)
                                      (e^2C_e\mathscr R_E)}.
\]
The factor four before the scalar energy is from the two
label changes and the comparison of the Gaussian densities.

For exterior \(D_j\), \(e^2C_e\mathscr R_{D_j}\le4L_{a_j}(B_j)\)
by \(w_p^2\le\exp(-|p+ez|^2/2)\) and the binary score lower
bound. For the core, (RC3) gives
\(e^2C_e\mathscr R_{\rm in}\le 2.4\cdot10^7 Q^2 J_{\rm ph}\).
Indeed \(\mathscr R_{\rm in}\le L_{\rm lin}\) and
\(C_e/\phi_{a_0}^{(2)}(p)<2\).
Every pair of distinct exterior tubes is separated by at least
\(b_{\rm out}\), since
\(|s_i\tau_i-s_j\tau_j|\ge\sqrt3(s_i+s_j)/2\).
The core and exterior are separated by at least
\(b_{\rm out}-eQ\ge3e^{1/3}\).
All the corresponding exponential factors are at most \(e^{10}\).
For example \(\exp(-x)\le 12!/x^{12}\) applies at
\(x\ge(3/2)e^{-4/3}\), and gives this bound for \(e\le10^{-60}\).
The same bound for \(\delta_b\) proves the preceding
spectator inequalities. The cross terms in the exact expansion
now cost at most \(384e^{10}L_{\rm out}\) among the rays and
\(4\cdot10^6 e^{10} Q\sqrt{J_{\rm ph}L_{\rm out}}\) between
the core and the rays. The former is at most
\(\mu d_0L_{\rm out}/4\); the latter fits in
\(J_{\rm ph}/20+\mu d_0L_{\rm out}/4\), since \(Q\le e^{-2/3}\).

Adding all estimates and the translation reserve (MP1) proves
(MG1). If \(p=0\) and the right side is zero, (QJ6) and
the positive binary score at all nonzero depths imply there
are no transfers of positive measure. The comparison thus
pays for the shift and for the unbounded normal tails under
the stated geometry. A relative argument across a seam with
nonzero transfers, and quantitative entry into appropriate
ray domains for arbitrary actual maximizers, remain open.

[Centered relative cross comparison](THREE_CELL_WEIGHTED_AVERAGED_GLUING.md)
· [Centered scalar and tensor estimates](THREE_CELL_THIN_EXTERIOR_SCHUR.md).

## Relative gluing across a seam with opposite transfers

Keep the quantities and prices of (MG1), and write \(q=e^{1/3}\).
Assume \(0<e\le10^{-60}\) and \(|p|\le q/4\). In fitted coordinates
\(x=p+s_j\tau_j+u_j n_j\), set
\[
 C_j=\{s_j>0,\ |u_j|\le s_j/8\}.
\]
Suppose an ordinary balanced planar partition \(A\) differs from \(T+p\)
outside \(B_{q/4}(p)\) only in these cones, with only the two incident
labels allowed to transfer in each cone. Split the transfers measurably
into an inner part \(D_I\) and three outer parts \(D_j\), with
\[
 D_I\subset B_q(p),\qquad
 D_j\subset C_j\cap\{s_j\ge q/2\}.
\]
Assume that for almost every pair from \(D_I\cap C_j\setminus B_{q/4}(p)\)
and \(D_j\) at physical distance less than \(q/16\), the two transfers
have opposite arrows. Here a transfer arrow specifies the original and
new label in order. For the three outer parts use either the low-profile
hypothesis of (MR4), or the high-profile and gauge hypotheses of (MR5).
For the latter, the core is the actual inner transfer set \(D_I\), and
one can use the tangent start \(b=q/4\) in the Gaussian-origin frame.
The profile tests are computed for the outer parts alone.

Let \(A_I\) retain precisely the inner transfers, and retain the
quantities \(J_{\rm ph}, L_{\rm out}\) of (MG1) for this split, with
\(Q=q/e=e^{-2/3}\). Then
\[
 S_r(T)-S_r(A)\ge
 8\cdot10^{-6}e|p|^2+\tfrac25 J_{\rm ph}
                         +10^{-11}(1-r)L_{\rm out}.             \tag{MG2}
\]
Equality of stability forces \(A=T\) in the chosen centered pose.
The comparison allows actual changes arbitrarily near both sides of the
seam and does not require the perturbed interfaces to be graphs.

Two sufficient geometric forms of the sign hypothesis are as follows.

* For each \(j\), split at \(s_j=b_j\) with \(q/2\le b_j\le3q/4\),
  putting the whole small core in the inner part. In the collar
  \(|s_j-b_j|<q/16\), assume that the arrows on the two sides are
  opposite, allowing arbitrary agreement points. The resulting inner
  part is in \(B_q(p)\), since \((3q/4)\sqrt{1+1/64}<q\).
* Alternatively, prescribe one of the two arrows on each ray to be the
  inner one and the other to be the outer one. If all inner-arrow
  transfers outside the small core lie in \(B_q(p)\), and the outer
  arrow outside that core occurs only at \(s_j\ge q/2\), use this
  arrow split. In the overlap the two transfer types can interleave
  with no ordering by tangent coordinate.

### Proof

The estimates for each of the separated pieces in (MG1) do not require
separation from the other pieces. (MP3) gives its same bound for \(A_I\)
with support radius \(Q\). The absolute tangent support of every outer
piece is at least \(q/2-|p|\ge q/4\), so the reflected tangent guard and
\(3\sigma\le b\le1\) of (MR4)–(MR5) hold with \(b=q/4\).
The mass and rotation identities in (MR5) apply because the actual
inner and outer defect fields sum to the original defect field and
\(D_I\subset B_1(0)\). For the spectator estimate on an outer piece,
\((rs_j-(1-r)\tau_j\cdot p)/\sigma\ge q/(4e)\), so the spectral and
spectator estimates of (MG1) remain valid with
\(\delta_b=\exp[-q^2/(32e^2)]\).

In the exact quadratic expansion about \(T+p\), the only cross
contributions that can reduce the deficit are those with positive label
dot product, since the Mehler density is strictly positive.
Every inner transfer in the small core is at least \(q/4\) from the
outer pieces. Outside the small core, any two transfers in different
cones are separated by at least \(q/4\): their tangent coordinates
are at least \(q/5\), and the distance is at least
\((\sqrt3/2-1/8)(s_i+s_j)>q/4\). This also separates the distinct
outer pieces. The remaining near pairs are on the same ray. The
arrow condition gives opposite defect vectors there, hence dot product
\(-2\). Drop these favorable cross terms.

The relative cross estimate in the proof of (MG1) applies to any
restricted set of pairs with the stated separation, even when the
individual supports are arbitrarily close. Indeed after the pointwise
comparison of kernels its positive right hand side is only enlarged by
restoring the unrestricted scalar integral. Thus the remaining cross
terms obey the same numerical bounds as in (MG1), because
\[
 \exp[-(q/16)^2/(6e^2)]\le e^{10},
 \qquad \delta_b\le e^{10}.
\]
For example \(\exp(-x)\le12!/x^{12}\) at
\(x=e^{-4/3}/1536\) proves the first inequality directly in the
stated range. The compact estimate, exterior self estimates, and
Young inequalities in (MG1) now give (MG2).

There is also a relative bound for sign exceptions in the hard
section version. For each of its two arrows \(\epsilon\) on ray \(j\),
let \(I_{j,\epsilon}\), \(O_{j,\epsilon}\) be the actual inner and outer
transfer sets of that arrow in the collar \(|s_j-b_j|<q/16\), omitting
inner transfers inside the small core. In the notation
\(R_E=e^2C_e\mathscr R_E\) from (MG1), subtract
\[
 96\sum_{j,\epsilon}\sqrt{R_{I_{j,\epsilon}}R_{O_{j,\epsilon}}}
\]
from the right side of (MG2) and the result holds without the local
opposite-arrow hypothesis. This is obtained by using zero separation
in the relative cross estimate on the same-arrow pairs in the collar;
every other potentially positive pair is still exponentially separated.

### A balanced example with a genuinely nonempty seam

For \(p=0\), use a common section \(b=5q/8\). On each ray put identical
binary normal graphs, shifted by a positive constant on
\([b-q/32,b)\) and a negative constant on \([b,b+q/32]\), with zero
height elsewhere. The heights can be made arbitrarily small. For
both intervals choose positive height magnitudes so that their
absolute signed Gaussian fiber masses times their respective integrals
of \(s\,d\gamma_1(s)\) coincide. Such a choice exists by monotonicity
and continuity of the one-dimensional Gaussian interval mass, starting
with a sufficiently small inner height. The three pairs are related
by cyclic rotation, which gives exact label balance. The chosen moment
identity gives the centroid rotation gauge, since on an incident
transfer the infinitesimal reference rotation test is a common signed
multiple of the tangent coordinate. The height guard of (MR5) holds
when the two magnitudes are small enough. Thus (MG2) compares a
balanced partition with no gap between the inner and outer transfers.
The remaining geometric question is whether every actual maximizing
partition can be put in a fitted pose with one of these sign controls
or with a different relative bound for the positive cross terms.

### A quantified error in the rotation gauge

In the high-profile branch define the residual in the chosen centered
orientation by
\[
  \mathfrak g=\sum_i\int (Jc_i)\cdot x\,
                      (1_{A_i}-1_{T_i})\,d\gamma_2(x).
\]
All conclusions of (MG2) still hold if that branch uses
\(\mathfrak g^2\le M_\circ/6000\) instead of an exact zero gauge.
Without this bound, the same comparison holds with the additional
debit \(30k\mathfrak g^2\) in the high-profile branch.

Indeed the first absolute tangent bound of (MR5) changes to
\(|\sum_j\langle s,m_{a,j}\rangle|\le |\mathfrak g|+\eta+1.4|p|\).
Using \(\sum_j\|m_{a,j}-m_{0,j}\|_2^2\le9|p|^2M_\circ\), this gives
\[
 \big|\sum_j\langle s,m_{0,j}\rangle\big|^2
  \le 4\mathfrak g^2+4\eta^2+8|p|^2+54|p|^2M_\circ.
\]
The centered-mean estimate of (MR5) is unchanged because it comes
from the exact label masses. Substitution in the first line of (XS9)
therefore bounds the total first odd Hermite mass by
\(.4M_\circ+42(|p|^2+\eta^2)+3\mathfrak g^2\).
Here the extra factor on \(|p|^2M_\circ\) is less than 163,
still absorbed by \(.4-(11/10)(1-2/\pi)\).
The cutoff in (XS22) doubles the allowance for \(\mathfrak g^2\),
so the dual-square cost in the scalar estimate increases by less than
\((9/10)(19/20)(8/5)^2\cdot6k\mathfrak g^2<14k\mathfrak g^2\).
Mixing with the tensor estimate and passing to both labels give an
extra debit less than \(30k\mathfrak g^2\) in (MR5). The claimed guard
pays it from \(kM_\circ/100\). The low-profile branch uses no gauge.

### Selecting the comparison pose from three seam graphs

Let \(q=e^{1/3}\), \(0<e\le10^{-60}\), and
\(\Delta=8e\sqrt{\log(1/e)}\). Choose an initial reference
\(Y_0=T_0+p_0\) with \(|p_0|\le q/8\). Use its ray coordinates
\((t_j,u_j)\), with \(n_j=J\tau_j\) pointing into the upper incident
label, where \(J\) is the same quarter turn on all three rays.
Suppose that outside \(B_{q/8}(p_0)\) all transfers use only the two
incident labels and are in the old cones \(|u_j|\le t_j/16\).

Suppose that each chosen \(B_j\in[9q/16,11q/16]\) has an ordinary
binary graph \(u_j=f_j(t_j)\) on
\[
        |t_j-B_j|\le2\Delta+H,\qquad |u_j|\le q/8,
        \qquad 0\le H\le q/10000,
\]
with \(|f_j(B_j)|\le H\) and \(|f'_j|\le1/10\). A Lipschitz graph
and an almost-everywhere derivative bound suffice.

Set \(h_j=f_j(B_j)\). Define \(\vartheta\in(-\pi/2,\pi/2)\) and \(p\)
by
\[
 \tan\vartheta=\frac{\sum_j h_j}{\sum_j B_j},\qquad
 p=p_0+\frac23\sum_j
        \cos\vartheta\,(h_j-B_j\tan\vartheta)n_j^{\vartheta},   \tag{MG3}
\]
where superscript \(\vartheta\) rotates an entire reference frame by
that angle. Suppose, for each \(j\), that on the graph interval
\(f'_j-\tan\vartheta\) has one sign almost everywhere. Then the
seam sign hypothesis of (MG2) holds for the new pose \(p+T_0^\vartheta\)
with collar half-width \(\Delta\) in place of \(q/16\). The proof of
(MG2) with that change retains its constants, since
\(\exp[-\Delta^2/(6e^2)]\le e^{10}\). In particular the condition
holds on three exact affine pieces. For affine approximations
of slopes \(\lambda_j\) and derivative errors at most \(\epsilon_j\),
the same condition follows from \(|\lambda_j-\tan\vartheta|\ge\epsilon_j\).

The high-branch rotation gauge remains exact if the initial gauge is
exact and the samples satisfy \(\sum_j f_j(B_j)=0\). If the graph
hypotheses and monotonicity needed for \(\vartheta=0\) hold uniformly
for \(B_j\) in respective compact subintervals, such samples exist
whenever the sum of their three height ranges contains zero. Indeed
continuity gives an interval as each height range, so their Minkowski
sum is the set of attainable sums. Without this exact choice, use
\(\mathfrak g^2\le M_\circ/6000\) in the high branch. If the initial
gauge is exact then a sufficient explicit guard is
\(\tan^2\vartheta\le M_\circ/4000\). The quantities of (MR4)–(MR5) are
always evaluated for the new split in the new pose.

For the finite-tangent guard in the high branch, a sufficient
initial condition is that old transfers outside the small core, on
the portion \(t_j\le3R_0\) of each of the three old rays, obey
\(|u_j|\le w\), with
\[
                   w+3H+3R_0(16H/(9q))\le 1/(16D),
\]
where \(R_0,D\) are the constants of (MR5). The low branch needs
neither a rotation gauge nor this finite-tangent guard.

#### Geometry of the fitted pose

Since the three normals sum to zero and their pairwise scalar products
are \(-1/2\), the centered coefficients in (MG3) give exact normals
\(n_j^\vartheta\cdot(p-p_0)=\cos\vartheta(h_j-B_j\tan\vartheta)\).
Thus \(p_0+B_j\tau_j+h_jn_j\) lies on the new ray line.
Write \(a=(B_1,B_2,B_3)\) and \(h=(h_1,h_2,h_3)\).
After subtracting the orthogonal projection of \(h\) to constants,
the Euclidean norm of the centered coefficient vector is at most
\(\sqrt3 H+|\sum h_j|\|a-\bar a\mathbf1\|/\sum B_j\).
Using \(\|a-\bar a\mathbf1\|\le\sqrt3 q/8\) and the norm
\(\sqrt{2/3}\) of the scaled normal map on the centered label plane
gives \(|p-p_0|\le3H\). Also
\(|\tan\vartheta|\le16H/(9q)<1/5000\).
In particular \(|p|\le q/4\). The new longitudinal sample
coordinates \(b_j\) differ from \(B_j\) by at most \(4H\),
hence belong to \([q/2,3q/4]\).

Outside \(B_{q/4}(p)\) one is outside the initial small core.
Every old exterior transfer in an old cone lies at \(t_j>q/5\).
For each such point its new tangent is at least
\((\cos\vartheta-|\sin\vartheta|/16)t_j-3H>.99t_j\), and its
normal absolute value is at most
\((1/16+|\sin\vartheta|)t_j+3H<.065t_j\). Thus it is in the new
cone of aperture \(1/8\). A point outside \(B_{q/4}(p)\) where the
old and new references differ must also lie in an old cone of
aperture \(1/16\). Indeed, writing \(y=x-p_0\), the direction of
the rotated-back point \(U_{-\vartheta}(x-p)\) differs from that
of \(y\) by less than .01 radians, since their vector difference is
at most \(|\vartheta||y|+3H\) and \(|y|\ge q/4-3H\).
A changed reference label must be within that angle of a boundary
ray and only the incident pair can change. Therefore all new exterior
transfers have the required incidence and cones. For the finite
height assertion, new outer tangent up to \(2R_0\) in the Gaussian
origin frame implies old relative tangent below \(3R_0\). On an
old defect use the assumed \(|u_j|\le w\). On a defect caused only by
the reference difference, the old and new reference normal signs
are opposite, so the new normal depth is at most the offset-plus-
rotation term \(3H+3R_0|\sin\vartheta|\). Normal mass sorting keeps
its threshold within the resulting depth cap.

For a point at new coordinates \((s,v)\) near the new section,
its old tangent satisfies
\(t-B_j=\cos\vartheta(s-b_j)-\sin\vartheta v\).
Throughout the new cone with \(|s-b_j|<\Delta\), one has
\(|v|<q/8\), \(|t-B_j|<2\Delta+H\), and the old normal also obeys
\(|u|<q/8\), by the angle and apex bounds and \(b_j\le3q/4\).
The actual upper label is exactly the positive sign of
\(F(v)=u(v)-f_j(t(v))\), whose derivative in \(v\) at fixed \(s\)
is \(\cos\vartheta+f'_j(t(v))\sin\vartheta>1/2\).
At the new reference line \(v=0\),
\[
 F(0)=h_j+\sin\vartheta(s-b_j)
                 -f_j(B_j+\cos\vartheta(s-b_j)).
\]
The derivative-sign condition shows that \(F(0)\) has opposite
signs on the two sides. Monotonicity in \(v\) then forces the
opposite transfer arrows exactly as required in (MG2). Zero
values of \(F(0)\) give agreement on those fibers.

Finally rotation of the reference through \(\vartheta\) changes the
exact centered gauge to \(G_0\cos\vartheta-B_A\sin\vartheta\), where
\(G_0\) is the old gauge and
\(B_A=\sum_i\int c_i\cdot x\,1_{A_i}\,d\gamma_2(x)\).
The reference contribution is zero in its own orientation, and
\(|B_A|\le\sqrt{2/3}\) by Cauchy--Schwarz. This proves the claimed
approximate gauge guard when \(G_0=0\).

### An alternative slope entry for the shifted high-profile estimate

Keep the geometry, guard \(D=1+\sqrt{2\log(10^6/d_0)}\), and
large-profile condition \(M_\circ\ge10000|p|^2\) of (MR5). In place of
its finite height cap, assume the sorted normal shifts \(h_j(s)\),
extended by zero below the outer support, are \(1/(4D)\)-Lipschitz
on \(s\le2R_0+D\sigma\). No height bound is required, and no slope
bound is needed beyond that finite interval. Allow an approximate
rotation gauge \(\mathfrak g^2\le M_\circ/200\).
Then the outer binary self terms obey
\[
  \sum_j{\cal D}_j^\beta\ge
          \tfrac{d_0}{5}L_{a,\mathrm{out}}
                      +.08kM_\circ-238k\eta^2.                \tag{MG7}
\]
This suffices in (MG2). In the hard-section chart at an exact
crossing of the reference ray, the exterior graph has zero height
at the section. A slope bound on that graph then passes directly
to the zero-extended threshold for its outer piece.

To prove (MG7), first apply the centered sorted comparison to
\(m_j=m_{0,j}\). Its derivative is bounded by
\(\phi(0)/(4D)<1/(10D)\) over the assumed finite interval. Thus
\(|m_j(s)-m_j(t)|\le\sigma/10\) for the close pairs
\(|s-t|\le D\sigma\) with one endpoint at most \(2R_0\).
On these pairs (XS25) bounds the normal kinetic integrand below
by \(.95(m_j(s)-m_j(t))^2/\sigma\). Use nine tenths of the kinetic
term for this bound, and one tenth for the global
\(\Psi_\sigma/10\) bound in the same section. In (XS21) restrict
\(E_D(m_j)\) to the indicated close pairs for the first cutoff.
This leaves \(E_D(\chi m_j)\) unchanged, since it vanishes when
both endpoints exceed \(2R_0\). The cutoff bound (XS20) and
the distant drift bound for \(\psi m_j\) are unchanged.

The leading odd-mode budget proved for (MR5), with the approximate
gauge allowance, is
\(.4 V_\chi+84(|p|^2+\eta^2)+6\mathfrak g^2+10^{-6}M_\circ\).
Consequently the inner quadratic bound in (XS22) contributes at
least \((2d_0-\zeta-d_0/250)V_\chi
       -168d_0(|p|^2+\eta^2)-12d_0\mathfrak g^2
       -2\cdot10^{-6}d_0 M_\circ\)
before its cutoff coefficients. The coefficient on \(k V_\chi\)
after them is at least
\((.9)(.95)(10/11)(2-1/11520-1/250)>1.55\).
The distant bound is at least \(24e V_\psi\), including the
\(\Psi_\sigma\) cutoff loss. Subtract the global diagonal cost
\((4/\pi)kM_\circ\) and the bounded cutoff errors as in (XS20)–(XS22).
The centered scalar bound is thus at least
\(.27kM_\circ-132k(|p|^2+\eta^2)-10k\mathfrak g^2\).
Use the common version of (MR3) and its high-profile constants
to reduce the coefficient \(.27\) to \(.26\) for the shifted
scalar bound. This step needs only the already verified per-ray
diagonal comparison and measurability of the full threshold.

Mix one tenth of the shifted Schur bound
\(d_0 L_{a,\mathrm{out}}-1.3kM_\circ\).
The resulting scalar bound retains \(.104kM_\circ\), and costs
at most \(119k(|p|^2+\eta^2)+9k\mathfrak g^2\) aside from the
positive \(d_0 L_{a,\mathrm{out}}/10\).
Absorb \(119k|p|^2\) by the large-profile condition, double for
the two labels, and use the same price correction as in (MR5),
less than \(.01kM_\circ\). This leaves at least \(.17kM_\circ\).
The approximate gauge costs at most another \(.09kM_\circ\).
These estimates give (MG7).

### A quadratic seam allowance from slope oscillation

Retain the hypothesis of (MG3) through the definition of the fitted
pose, except for its sign assumption on the derivatives. Retain the
applicable profile and gauge hypotheses of (MG2) in this pose. Use
\(\Delta=8e\sqrt{\log(1/e)}\) and the hard sections \(s_j=b_j\) through
the three fitted crossings. Suppose that the essential oscillation
of \(f'_j\) on every old tangent interval of length at most \(2e\)
in the graph collar is at most \(D_j\). Then
\[
 S_r(T)-S_r(A)\ge
 8\cdot10^{-6}e|p|^2+\tfrac25 J_{\rm ph}
       +10^{-11}(1-r)L_{\rm out}
       -\tfrac1{20} e^2\sum_j D_j^2.                         \tag{MG8}
\]
The right side additionally retains \(kM_\circ/200\) in the high
branch using (MR5), including its approximate gauge in (MG2).
With (MG7) it retains \(.08kM_\circ\).
For example, the seam allowance can be paid from half the
translation reserve when \(e\sum_jD_j^2\le
8\cdot 10^{-5}|p|^2\). In the high branch using (MR5) it can also
be paid from half the profile reserve when
\(e^2\sum_jD_j^2\le k M_\circ/20\).

The proof uses the crossing rather than the orientations of the
two transfers. The statement allows an arbitrary number of local
changes of sign in \(f'_j-\tan\vartheta\).

Indeed the pose fit and cone geometry of (MG3) do not use its
derivative-sign condition. In the fitted coordinates each binary
interface is an ordinary graph \(v=g(s)\) with \(g(b_j)=0\) on
\(|s-b_j|<\Delta\). The graph exists by the strictly monotone
normal test in (MG3) and the pure lateral regions. Equivalently,
project the old graph onto the new tangent. Its derivative in
the old tangent is \(\cos\vartheta+f'_j\sin\vartheta>0\);
the two endpoints of the old interval of radius \(2\Delta+H\)
project to both sides of the new interval of radius \(\Delta\).
In the new graph,
\[
  g'(s)=\frac{f'_j(t)-\tan\vartheta}{1+f'_j(t)\tan\vartheta},
  \qquad
  \frac{dt}{ds}=(\cos\vartheta+f'_j(t)\sin\vartheta)^{-1}.
\]
The second expression has absolute value less than \(1.001\).
The fractional linear map in the first expression has derivative
at most \(1.001\) on \([-1/10,1/10]\), using
\(|\tan\vartheta|<1/5000\). Denote by \(A_-(x)\) and \(A_+(y)\)
the mean fitted slopes on \([b_j-ex,b_j]\) and
\([b_j,b_j+ey]\), respectively, for \(0<x,y<\Delta/e\).
Between any two points in those intervals the distance in the
old tangent is at most \(1.001e(x+y)\). By chaining subintervals
of old length at most \(2e\), and then averaging their slope
differences,
\[
 |A_-(x)-A_+(y)|\le 1.001D_j(1+.501(x+y)).
\]
For Lipschitz graphs this argument can use only Lebesgue points
of the old slope, subdividing into intervals with strict length
less than \(2e\). Take the limit for the exceptional distances
where the upper bound is an integer.

The signed physical strip heights on the two fibers are
\(-ex A_-(x)\) and \(ey A_+(y)\). After division by \(e\), the
product of the two unsigned strip lengths, restricted to pairs
with the same transfer arrow, is exactly
\[
 xy[-A_-(x)A_+(y)]_+
          \le\tfrac14 xy(A_-(x)-A_+(y))^2.
\]
Use the kernel in (MG1) and \(w_p\le1\), and bound the normal
Gaussian exponential by one. The label dot product on a
same-arrow pair is two, and the quadratic expansion counts
both endpoint orders. The full positive cross loss in this
collar is therefore at most
\[
 \frac{e^2 C_e}{2\pi b_0^2}
 \iint_{(0,\Delta/e)^2}
     xy e^{-(x+y)^2/(2b_0^2)}
             (A_-(x)-A_+(y))^2\,dx\,dy.
\]
Here \(C_e=(2\pi r)^{-1}\) and \(b_0^2=a_0^2/r\),
\(a_0^2=(1+r)/2\). For the numerical bound extend the integral
to the positive quadrant. With \(z=x+y\) its moment factor
becomes
\[
 \tfrac16\int_0^\infty z^3 (1+.501z)^2
                    e^{-z^2/(2b_0^2)}\,dz .
\]
This is at most \(1.34\), using \(b_0^2\le1.01\) and the
moments \(2b_0^4,3\sqrt{\pi/2}b_0^5,8b_0^6\) in orders
three, four and five. Since \(C_e/(2\pi b_0^2)<.026\),
the coefficient is at most \(1.34(.026)(1.001)^2<1/20\).
Cross pairs on different rays or with an endpoint outside
the collar still satisfy the distance estimates of (MG2).
The latter assertion uses \(|s-t|\ge\Delta\) for a pair on
opposite sides of the hard section with one endpoint
outside its collar. These facts give (MG8) by the same
quadratic expansion.

In the high-profile branch all the terms of (MR5) used in
(MG2) are unchanged. Its coefficient \(k/100\) on \(M_\circ\)
was dropped there. Even with the allowed rotation gauge
\(\mathfrak g^2\le M_\circ/6000\), its associated extra loss
\(30k\mathfrak g^2\) leaves \(kM_\circ/200\). The coefficient
in (MG7) similarly remains after the other terms are accounted
for. The two displayed absorption tests leave positive reserve
in each of their stated cases.

An explicit \(D_j\) comes from (AF17) or (AF23) when a price
tie admits a Lipschitz binary graph extension of slope
\(\Lambda\le1/100\) and forcing bounds \(\epsilon_1,\epsilon_0\)
in the convention of those statements. If the forcing interval
in noise coordinates extends \(L\ge4\Delta/e\) on either side
of the crossing, apply (AF23) to the old graph centered at its
crossing. Only the part within \(2\Delta/e\) of zero is needed
for the slope estimate on the paired points. It gives
\[
 D_j=46\left[
 \frac{\Lambda}{1+L/2}
 +\frac{\min((1+L)\epsilon_1,\epsilon_1+2\epsilon_0)}{\phi(0)}
 \right]
\]
for the proof above. The same proof allows distinct collars
and forcing data on the three rays. This use of (AF23)
requires lower bounds on the observed binary graph window
and its agreement radius in the score comparison. It does
not infer them from the global sheet topology.

The sign-free estimate remains conditional. For actual
maximizers (CB1)–(CB5) furnish quantitative collars at a
regret-dependent radius. As stated they do not put those
collars in the section interval of (MG3), or establish the
confinement and gauge of the same fitted pose. A bound on
\(D_j\) independent of \(p,J_{\rm ph},M_\circ\) also cannot
give relative absorption uniformly as all these quantities
tend to zero. This last distinction persists even if a
coarse collar is supplied at the correct radius.

### Hard sections in the observed collar

The same bound (MG8) holds if the observed binary graph in (MG3)
is available only on \(|t_j-B_j|\le\Delta\), with the same normal
window, height at \(B_j\), slope and oscillation bounds. Fit the
pose by (MG3) and make the hard sections at the old coordinates
\(t_j=B_j\). Keep the profile and gauge hypotheses on the exterior
parts of this split. In particular any use of (MG7) requires its
Lipschitz bound for the actual sorted outer thresholds.

The new reference line in the old coordinates is
\(u_j=h_j+\tan\vartheta(t_j-B_j)\). Outside the small core
the proof of (MG3) puts every defect in both the old cone of
aperture \(1/16\) and its new cone of aperture \(1/8\), with the
same incident labels. For \(t_j\ge B_j\) the new tangent is at
least \(.99 B_j>q/2\). For \(t_j<B_j\) the defect's distance
from \(p\) is at most \(B_j\sqrt{1+1/256}+3H<q\).
Thus the split has the support properties used in (MG2).

In the observed collar all defects are between the actual graph
and the new reference line. Their signed heights vanish at
\(t_j=B_j\). Apply the strip proof of (MG8) directly in these
old orthonormal coordinates, with slopes \(f'_j-\tan\vartheta\).
The old slope oscillation controls differences of mean slopes
without the change-of-coordinates factors. The pointwise bound on
the midpoint weight remains \(w_p\le1\) in these coordinates.
If a same-ray pair crosses the section and lies outside that
collar at either endpoint, the old tangent separation is at least
\(\Delta\), so the far-pair bound still applies. Distinct rays and
the inner core have the same separation as in (MG2). This proves
(MG8) for the shortened graph requirement. It permits using a
section at an observed crossing without asking the graph to
extend by the height of that crossing. A common observed collar,
the confinement, and the relative absorption of the positive
cross term remain necessary for this application.
