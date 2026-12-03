# Profile-sensitive sine comparison at correlation 77/100

At \(\rho=77/100\), the regular simplex uniquely maximizes Gaussian noise stability among balanced three-cell partitions in every admissible dimension. The comparison uses the full radial modal bootstrap and proves a stronger first sine gain from the shape of the radial profile. The directed bootstrap is at this single rate. A separate relative
rate comparison below extends its conclusion to a stated left-hand
interval.

[Additive phase comparison and its balance hypotheses](THREE_CELL_ADDITIVE_PHASE_COMPARISON.md) · [First sine functional, FM1](THREE_CELL_FIRST_SINE_MOMENTS.md) · [Positive extraction budget, PT8](THREE_CELL_PRICED_PHASE_COMPARISON.md)

## Priced sine support

In the radial variable \(y\) of the full-row comparison, set \(d=1-\rho^2\), \(dn=2y e^{-dy^2}dy\), and \(z=p-p_*\) for the radial widths \(p\in\Delta_3\) and \(p_*=(1/3,1/3,1/3)\). Ordinary balance gives \(\int z\,dn=0\). The Hilbert space has measure \(W\,dn\), with \(W=yQ(y)e^{-\rho^2y^2}/4\) on \(y<10\) and \(W=11/25\) on the exterior. The first tilted law is \(w_1\,dn\), where \(w_1=2y e^{-\rho^2y^2}/\sqrt\pi\).

At the current stage, let \(\varphi\) be the unit projected trial, \(a=\int W\varphi z\,dn\), and \(A=|a|\). The stage gives \(\|z-a\varphi\|_H^2\le h^2 A^2\), hence \(\|z\|_H^2\le(1+h^2)A^2\). The mode is
\[
 \varphi(y)=\frac{P(y)e^{-\rho^2y^2}-c}{W(y)\sqrt{\mathcal N}},
\]
with the center \(c\) and norm \(\mathcal N\) from ordinary-balance projection.

Write \(s_i=\mathbb E_{\mu_1}\sin(\pi p_i)\), \(\mu=\mathbb E_{\mu_1}z\), \(R=\mathbb E_{\mu_1}|z|^2\), and \(V=R-|\mu|^2\). The exact first combined coefficient is \(F=9/4-|s|^2-11R/4+5|\mu|^2/4\). To show \(F\ge qV\), put \(\ell=11/4+q\) and \(b=5/4+q\). If the sine vector lies in a box of radius \(\delta\) centered at \(u\), then for every centered \(\mu_0\),
\[
 |s|^2\le2u\cdot s-|u|^2+\delta^2,
 \qquad
 -|\mu|^2\le-2\mu_0\cdot\mu+|\mu_0|^2.
\]
Use any \(\lambda\ge0\), ordinary-balance price \(\xi\), and modal price \(\eta\). The adverse objective \(|s|^2+\ell R-b|\mu|^2\) has upper bound
\[
 \delta^2-|u|^2+b|\mu_0|^2+\lambda(1+h^2)A^2+\eta\cdot a
 +\int \max_{p\in\Delta_3}
 \left[w_1\big(2u\cdot\sin(\pi p)+\ell|z|^2-2b\mu_0\cdot z\big)
       -\lambda W|z|^2-\xi\cdot z-W\varphi\,\eta\cdot z\right]dn .
\]
This follows by the two tangent bounds, the Hilbert norm bound, and the two exact linear moments. In particular, all prices may be fixed independently of the unknown profile.

A simultaneous label permutation places \(a/A\) in the sector spanned by \((2,-1,-1)/\sqrt6\) and \((0,1,-1)/\sqrt2\) with angle in \([0,\pi/3]\). The support term is independent of \(A\) and angle. For each box the directional linear term is bounded by an angular endpoint or the Euclidean norm of its two coefficients. The resulting convex quadratic in \(A\) takes its maximum at an endpoint.

The first tilted raw moment obeys \(R\le(1+h^2)A^2\sup(w_1/W)\). The positive row coefficients bound the density ratio by \(8/(\sqrt\pi Q(0))\) on the core, and the flat exterior bound verifies the same constant. This gives a low-amplitude branch by the old first sine estimate. For the remaining amplitude interval, use the whole unit sine cube and angle sector. The checker verifies disjoint box interiors and exact total volume one after normalizing both the amplitude and angle intervals. Each box is closed, so this also covers every boundary point. Some boxes are excluded without integration using
\[
 s_i\le4\mathbb E_{\mu_1}p_i(1-p_i)
 \le 2(2/3-R),\qquad \sum_i s_i\le 4(2/3-R).
\]
The remaining boxes use the priced triangle maximum. This procedure includes unbalanced circular widths and shapes with no connectedness assumptions. The ordinary Gaussian balance remains an exact constraint.

## Directed support integration

Discretize the label triangle by equilateral triangles with side \(\sqrt2/g\). If the Hessian is bounded below by \(-L I\), the addition \(L/(3g^2)\) to the largest vertex value bounds the support on each small triangle. Add \(L|z|^2/2\) to make the objective convex and use the barycentric variance bound \(2/(3g^2)\). The sine curvature and the negative row-norm term give the required common lower Hessian bound.

Through \(y=8\), the four radial factors in the vertex objectives are polynomials times exponentials, with the modal factor split into two such terms. Apply the trapezoid enclosure to the maximum of the vertex objectives. A common upper bound for the absolute second derivatives gives error at most \(h_y^3\sup|f''|/8\) in each panel. In the tail use incomplete-gamma masses for the radial, row and tilted densities. The unit norm of \(\varphi\) bounds the absolute modal contribution by the square root of the remaining row mass. With \(Q(y)=\sum_jQ_jy^j\), the three tail masses used in the checker are
\[
 \begin{aligned}
 \int_8^\infty W\,dn
   &=\sum_j\frac{Q_j}{4}
       \left[\Gamma\!\left(\frac{j+3}{2},64\right)
             -\Gamma\!\left(\frac{j+3}{2},100\right)\right]
       +\frac{11}{25}\frac{e^{-100d}}d,\\
 \int_8^\infty w_1\,dn&=\frac{2}{\sqrt\pi}\Gamma(3/2,64),\\
 \int_8^\infty dn&=\frac{e^{-64d}}d .
 \end{aligned}
\]
The negative row-norm term can be dropped on the tail. The tilted integrand has upper bound \(2\sum_i u_i+\tfrac23\ell+2b\sqrt{2/3}|\mu_0|\), and \(|z|\le\sqrt{2/3}\) bounds both linear price terms. Integral bounds, inequalities and rational box coverage are checked with directed arithmetic.

## Fixed comparison

The support gains apply to every hypothetical adverse radial profile at the corresponding stage. The first extraction depends on the new mean and raw caps, so the checker retains the lower bound \(q\) on \(F/V\) and recomputes the separate negative reserve at every following stage. This uses the PT8 mixture only once. The existing additive second-tilt budget retains its independent activation guard. At each activation the checker rebuilds the modal ellipsoid, then matches its projected polynomial, row, norm, center and directed scalar caps to the support receipt. Its fixed-stage inputs include all directed clipping prices. The verifier applies each supplied clipping price only upon verifying its strict inequality.

| Stage, zero-based | \(q\) | Priced boxes | Analytic boxes | Largest directed upper bound |
|---:|---:|---:|---:|---:|
| 18 | \(9/5\) | 133 | 28 | 2.239136834 |
| 26 | \(12/5\) | 218 | 48 | 2.241533086 |
| 39 | \(53/20\) | 361 | 85 | 2.247934728 |

The same comparison yields a relative deficit for nonconstant radial widths. Let \(X=S_{\rm arc}(p)-S_{\rm arc}(p_*)\) be the aligned-arc gain and \(\|z\|_{H_0}\) the norm for the initial lower row. If \(X\ge-d\,10^{-5}\|z\|_{H_0}^2\), the stage inequality
\[
  \frac{X}{d}\le \mathcal Q_s(z)-(2-\tau)\|z\|_{H_s}^2
\]
implies \(\mathcal Q_s(z)\ge(2-\tau-10^{-5})\|z\|_{H_s}^2\). Here \(\mathcal Q_s\) is the retained kernel form, \(\tau\) is the omitted-mode bound, and \(W_s\ge W_0\) because every row increment is nonnegative and the flat exterior is fixed. This is the threshold that the modal, clipping and moment bounds use. Retained gains therefore apply successively even under the weaker starting hypothesis. The final centered norm plus the omitted-mode bound is less than \(2-10^{-5}\), giving
\[
 S_{\rm arc}(p_*)-S_{\rm arc}(p)>d\,10^{-5}\|p-p_*\|_{H_0}^2
 \qquad(p\ne p_*).
\]
The bound measures circular-width variation. The constant-width angular equality case is handled separately by the existing equality theorem.

The full directed comparison uses 54 gain updates. Its final norm is at most \(1.977800567\), below the comparison cutoff. All nonconstant balanced radial width profiles give a strict deficit even in the aligned-arc upper bound. The constant-width angular equality statement and dimension reduction yield the stated simplex uniqueness.

[Directed checker](check_three_cell_profile_sine.py) · [Exact support receipt](three_cell_profile_sine_support_77.json.xz) · [Full comparison receipt](three_cell_profile_sine_verification_77.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine.py
~~~


## Transfer to a left-hand correlation interval

Put \(r_0=77/100,\ d_0=1-r_0^2\), and work in physical radial
variable \(t=|x|^2/2\), with \(d\nu(t)=e^{-t}dt\).
Write
\[
  w(t)=W_0(\sqrt{t/d_0}),\qquad
  B(p)=\int w(t)|p(t)-p_*|^2\,d\nu(t).
\]
Since \(d_0\,dn=d\nu\) under this change of variable, the
relative deficit above gives \(X_{r_0}\le-10^{-5}B(p)\).
Here \(X_r\) denotes the aligned-arc gain at rate \(r\)
for the same physical width profile. For the comparison in \(r\), let \(e_i\) be the indicator of
the centered arc of width \(p_i(t)\) minus the reference arc.
These three signed functions are defined even when the
three comparison arcs overlap. Their angular absolute
integrals are \(|p_i(t)-1/3|\).
Write the exact aligned-arc comparison as
\[
       X_r=-2L_r+Q_r,\qquad
       L_r=-\sum_i\langle e_i,T_r1_{T_i}\rangle,\qquad
       Q_r=\sum_i\langle e_i,T_re_i\rangle .
\]
We compare the linear loss multiplicatively. Let
\(a=r|x|/\sqrt{1-r^2}\). The conditional score of one
reference sector as a function of angle \(\theta\) from
its bisector is \(U_a(\theta)\). Its derivative on
\(0\le\theta\le\pi\) satisfies
\[
 -U'_a(\theta)=g_a(\theta-\pi/3)-g_a(\theta+\pi/3),\qquad
 g_a(\phi)=\frac1{2\pi}\int_0^\infty s
                 \exp\bigl(-(a^2+s^2)/2+as\cos\phi\bigr)\,ds .
\]
This follows by integrating the angular density \(g_a\)
over the rotated sector. For \(0<k\le1\), substitute \(s=kv\)
in the difference at \(ka\). The squared displacement in
the dominant exponential is multiplied by \(k^2\), giving
a larger exponential. The difference factor uses
\(1-e^{-k^2u}\ge k^2(1-e^{-u})\) for \(u\ge0\), since the
first cosine is at least the second. Including the
Jacobian gives \(-U'_{ka}\ge k^4(-U'_a)\).
The score at the reference arc endpoint is the same across
labels at each radius. Subtract it in \(L_r\) using
\(\sum_i(p_i-1/3)=0\), and integrate the nonnegative score
differences from that endpoint. It follows that
\[
             L_r\ge k^4 L_{r_0},\qquad
 k=\frac{r/\sqrt{1-r^2}}{r_0/\sqrt{1-r_0^2}}\quad(r\le r_0).
                                                               \tag{PSL1}
\]

The quadratic term is monotone in \(r\) for the fixed functions
\(e_i\), since all their Hermite weights are nonnegative.
At \(r_0\) the planar Mehler kernel satisfies
\(M_{r_0}(x,y)\le d_0^{-1}\exp[r_0(t+s)/(1+r_0)]\),
where \(s=|y|^2/2\), by \(x\cdot y\le t+s\).
The angular absolute integrals and weighted
Cauchy–Schwarz therefore give
\[
  Q_r\le Q_{r_0}\le I_0 B(p),\qquad
  I_0=\int_0^\infty \frac{2y e^{-(1-r_0)^2y^2}}{W_0(y)}\,dy .
\]
Here the factor \(d_0^{-1}\) cancels with the Jacobian of
\(t=d_0 y^2\).
The checker gives \(I_0<70\) using the positive constant
coefficient of \(Q\) on \([0,1/20]\), directed lower row
enclosures on 200 panels up to \(y=10\), and the exact
flat-exterior integral. In each panel divide the exact
weighted numerator mass by the lower row enclosure.

Set \(\delta=r_0-r\). The derivative of
\(\log(r/\sqrt{1-r^2})\) is at most \(10/3\) on
\([3/4,r_0]\), hence \(1-k^4\le(40/3)\delta\).
Combining the exact deficit, (PSL1) and the quadratic bound gives
\[
 X_r\le k^4 X_{r_0}+(1-k^4)Q_{r_0}
 \le\left[-(1-\tfrac{40}3\delta)10^{-5}
           +\tfrac{40}3\cdot70\delta\right]B(p).
\]
The coefficient is strictly negative for
\(0\le\delta\le10^{-8}\).
For nonconstant widths the aligned-arc upper bound is
therefore strict. The constant-width angular equality
theorem applies at every positive rate in this interval.
Dimension reduction and Gaussian-to-discrete transfer give
simplex uniqueness and the sharp limiting balanced
low-influence voting bound throughout
\[
                [76999999/10^8,\ 77/100].
\]
The proof of this interval uses only the relative comparison at \(77/100\).
[Directed rate-transfer constants](check_three_cell_profile_sine_rate_transfer.py)
· [Lower direct comparison](THREE_CELL_ADDITIVE_POSITIVE_EXTRACTION.md#correlation-extension-with-the-polynomial-floor)


## Interpolation between two relative anchors

Write \(X_r\) for the aligned-arc gain at rate \(r\) for the same
physical width profile \(p\). For any endpoint \(s\) let
\(B_s(p)=\int W_{0,s}(\sqrt{t/(1-s^2)})|p(t)-p_*|^2\,d\nu(t)\),
where \(W_{0,s}\) is the initial flat row at \(s\) used by the
profile comparison. Suppose
\[
 383/500\le r_-\le r_+\le77/100,\qquad
 r_+-r_-\le1/2800,\qquad
 X_{r_\pm}\le-10^{-5}B_{r_\pm}(p)
\]
for every balanced profile with nonconstant widths. Then the
unique regular simplex comparison holds throughout \([r_-,r_+]\).
The relative inequality is the one proved by the profile replay
when every modal update uses adverse threshold \(2-\tau-10^{-5}\)
and the final centered norm plus its tail is below \(2-10^{-5}\).

Put \(u=r/\sqrt{1-r^2}\), \(a=u|x|\), and let
\(Y=a e_1+Z\) with \(Z\) standard planar Gaussian.
The derivative in \(a\) of the Gaussian mass of an angular
interval \([\alpha,\beta]\) is \(F_a(\beta)-F_a(\alpha)\), where
\[
 F_a(\theta)=\sin\theta\,\phi(a\sin\theta)\Phi(a\cos\theta).
\]
Indeed boundary flux across each ray uses the normal component
\(\sin\theta\) of the translation and the half-line tangential
integral of the Gaussian density. This applies also to angular
intervals that cross \(\pi\). For \(\theta_0=\pi/3\), move an arc
endpoint through angular distance \(v\) from \(\theta_0\).
The positive score gap for an inward move to \(\theta_0-v\)
is the angular mass on \([0,v]\) minus that on
\([2\theta_0-v,2\theta_0]\). For an outward move to \(\theta_0+v\)
it is the mass on \([0,v]\) minus that on
\([2\theta_0,2\theta_0+v]\).
Thus the second \(a\)-derivative is \(\partial_a F_a(v)\) plus
a difference of \(\partial_a F_a\) over an angular interval
of length \(v\) contained in \([\theta_0,4\theta_0]\).

To bound that difference put \(H(t)=e^{t^2/2}\Phi(t)\).
The integral formula \(H(t)=\phi(0)\int_0^\infty e^{-z^2/2+tz}dz\)
shows that \(H,H'\) are increasing,
and \(H'=t H+\phi(0)\). With \(c=\cos\theta,\ b=\sin\theta\),
\[
 \begin{split}
 \partial_a F_a(\theta)&=\phi(0)e^{-a^2/2}
                  [-a b^3 H(ac)+\phi(0)bc],\\
 \partial_\theta\partial_a F_a(\theta)
   &=\phi(0)e^{-a^2/2}
         [-3a b^2 c H(ac)+a^2b^4 H'(ac)+\phi(0)(c^2-b^2)] .
 \end{split}
\]
On \(0\le v\le2\theta_0\), the first derivative
\(\partial_a F_a(v)\) is at most \(\phi(0)^2e^{-a^2/2}v\).
On the comparison interval for the second derivative, \(c\le1/2\),
\(|3b^2c|\le2/\sqrt3\), and \(H(ac)\le e^{a^2/8}\),
\(H'(ac)\le(a/2)e^{a^2/8}+\phi(0)\).
The second \(a\)-derivative of each positive gap, divided by \(v\),
therefore has upper bound
\[
 C(a)=\phi(0)(2a/\sqrt3+a^3/2)e^{-3a^2/8}
                       +\phi(0)^2(a^2+2)e^{-a^2/2}.
\]
Integrate the gap over \(0\le v\le\pi|p_i(t)-1/3|\) with angular
density \(1/\pi\). Since \(a=u|x|\) and \(|x|^2=2t\),
this gives \(2\partial_u^2 L_r\le
\pi\int |x|^2 C(u|x|)|p(t)-p_*|^2\,d\nu(t)\).

Differentiation under the radial integral is valid. First and second
derivatives of the translated Gaussian angular masses in \(a\)
have uniform bounds from the corresponding Gaussian Hermite
\(L^1\) norms. Differentiation in \(u\) therefore costs at most a
polynomial in \(|x|\), which is integrable.

For the quadratic interaction use its termwise twice differentiable Hermite series in
\(r(u)=u/\sqrt{1+u^2}\). The second derivative of \(r(u)^m\)
is
\[
 m u^{m-2}(1+u^2)^{-m/2-2}(m-1-3u^2).
\]
All degrees \(m\ge6\) therefore contribute nonnegative curvature.
For each of the first five degrees let \(K_m(x,x)\) be the diagonal
of the orthogonal Hermite projection. The angular absolute transfer
of each label at radius \(|x|\) has integral \(|p_i(t)-1/3|\).
Using the evaluation norm \(\sqrt{K_m(x,x)}\), then weighted
Cauchy–Schwarz in radius, gives for every \(s\) in the endpoint range
\[
       W_m(e)\le B_s(p)\int
                 \frac{K_m(x,x)}{W_{0,s}(\sqrt{t/(1-s^2)})}\,d\nu(t).
\]
The diagonal only depends on the radius and its finite Hermite
polynomial is evaluated on \((|x|,0)\).

The directed check encloses the score-curvature ratio pointwise
by dividing \(\pi|x|^2 C(u|x|)\) by the initial row. It bounds the
five Hermite integrals using the same positive row coefficients
on each panel. Use the first row coefficient near zero and the
flat exterior row past \(y=10\) in both checks.
These bounds hold uniformly in the curvature rate \(r\) and in
the rate \(s\) defining the row. They give
\(\partial_u^2 X_r\ge-41.22\,B_s(p)\).
Taking \(s\) separately at the two endpoints gives this bound with
\(B_*=\min(B_{r_-}(p),B_{r_+}(p))\).
The ordinary chord bound for a function with second derivative at least
\(-41.22\,B_*\) adds at most \(41.22 B_*(u_+-u_-)^2/8\) to the
linear interpolation of its endpoint values. This error is strictly
less than \(10^{-5}B_*\) for the stated width in \(r\).
Nonconstant width profiles thus give strict deficit on the complete
joined interval. The constant-width angular equality case and
dimension reduction give the uniqueness assertion.

A relative certificate on a short slab also supplies usable endpoint
reserves. For a slab starting at \(l\) the positive initial row
coefficients use powers of \(l\) up to degree 96. At a rate \(s\) in
the slab, the row is at least \((l/s)^{96}W_{0,s}\) throughout the
core, and the same lower comparison holds in the common flat exterior.
Indeed the Gaussian factor and the scaled radial variable at the
actual rate \(s\) are the same in both rows. If the slab width is at
most \(1/4000\) and \(s\ge383/500\), the loss factor is greater than
\(24/25\). Consequently two such slab-derived endpoint reserves,
or one such reserve and the singleton reserve at \(77/100\), suffice
for the interpolation when \(r_+-r_-\le1/3000\). Its error bound is
less than \((24/25)10^{-5} B_*\).

[Directed two-anchor curvature check](check_three_cell_two_anchor_curvature.py)

### A sufficient reserve for the wider join to \(31/40\)

On \([3081/4000,31/40]\), the same curvature calculation gives
\(\partial_u^2 X_r\ge-43 B_s(p)\) for either endpoint row.
The directed chord error with the unrounded curvature enclosure
is less than \(0.001852 B_*\). The preceding closed slab's
initial row at \(3081/4000\) retains a factor of more than \(0.969\)
of the singleton row, by \((3080/3081)^{96}>0.969\).
Thus endpoint reserves of \(1/500\) would give strict comparison
throughout this wider join, even with the smaller lower endpoint
row. Such a reserve has to enter the adverse threshold at each
stage of the endpoint bootstrap to control its profiles and prices.
The terminal spectral norm alone supplies no bound on that
earlier adverse-profile set.

[Directed wider-join scalar calculation](check_three_cell_two_anchor_curvature_775.py)

Unequal reserves can also be used. If the two singleton endpoint
reserves are \(\epsilon_-,\epsilon_+>0\), use \(B_*\) in their
linear interpolation. At interpolation parameter \(0<t<1\), divide
the two endpoint costs by \(t(1-t)\). Their coefficient has minimum
\[
  \min_{0<t<1}\left(\frac{\epsilon_-}{t}+
                    \frac{\epsilon_+}{1-t}\right)
                 =(\sqrt{\epsilon_-}+\sqrt{\epsilon_+})^2 .
\]
Thus a curvature bound \(C\) suffices when
\(C(u_+-u_-)^2/2<(\sqrt{\epsilon_-}+\sqrt{\epsilon_+})^2\).
A row conversion factor multiplies its endpoint reserve before this
comparison. On \([31/40,39/50]\), the directed curvature is below
44 and \(C(u_+-u_-)^2/8<0.002218\) using its unrounded bound.
Consequently reserves \(1/500\) and \(1/400\) at the respective
singleton endpoints would suffice for the second join.
