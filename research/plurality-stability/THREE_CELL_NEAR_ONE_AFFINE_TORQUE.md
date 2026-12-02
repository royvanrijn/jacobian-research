# Affine decay and synchronization of three Gaussian interfaces

A long binary graph admits a local affine fit from its slope
equation. The estimate uses its Lipschitz bound and no bound
on its total height oscillation. For a stationary Gaussian pair
the slope forcing does not contain the constant score prices.
A corrected Gaussian torque flux supplies compatibility of
the three fitted line offsets at a junction.

## The slope equation and affine fit

Let \(\phi,\Phi\) be the standard one-dimensional normal density
and distribution function, and \(G\) the planar unit Gaussian
density. Take a globally \(\Lambda\)-Lipschitz graph \(f\), extending
a specified collar if necessary. Set \(w=f'\) and
\[
 F(s)=\int\phi(z)\bigl[\Phi(f(s)-f(s+z))-1/2\bigr]\,dz .
\]
This is half the score difference of the two graph phases at
\((s,f(s))\), with the upper phase positive. The difference
quotients of the integrand are dominated by
\(2\Lambda\phi(0)\phi(z)\). Differentiating almost everywhere
and changing variables to \(t=s+z\) gives
\[
 F'(s)=\int k_f(s,t)(w(s)-w(t))\,dt,\qquad
 k_f(s,t)=\phi(s-t)\phi(f(s)-f(t)).
 \tag{AF1}
\]
The kernel is symmetric and lies between
\(\phi(0)\phi(s-t)\exp(-\Lambda^2(s-t)^2/2)\) and
\(\phi(0)\phi(s-t)\).

If \(|F'|\le\epsilon_1\) on \([-2R,2R]\), use the cutoff from
(AG9), equal to one on \([-R,R]\) and with
\(\int|\chi'|^2=2/R\). Testing (AF1) with \(\chi^2 w\) and
symmetrizing gives
\[
 \iint_{[-R,R]^2} k_f(s,t)(w(s)-w(t))^2\,ds\,dt
       \le E_R:=\frac{2\phi(0)\Lambda^2}{R}
                              +8\epsilon_1\Lambda R .
 \tag{AF2}
\]
The cutoff error follows from
\((w_s-w_t)(\chi_s^2w_s-\chi_t^2w_t)
=(\chi_s w_s-\chi_t w_t)^2-w_sw_t(\chi_s-\chi_t)^2\),
\(|w|\le\Lambda\), and the unit variance of the tangential
Gaussian. There is no height factor. For constant
\(\epsilon_1>0\) the two terms balance at
\(R=\sqrt{\phi(0)\Lambda/(4\epsilon_1)}\) if such a collar
is available. A straight graph, including \(\Lambda=0\),
has zero excess.

For \(M\ge1,\ R\ge M+1/4\), let
\(k_*=\phi(1/2)\phi(\Lambda/2)\). Cover \([-M,M]\) from
the left by \(N=\lceil8M\rceil\le9M\) cells of length \(1/4\),
and let \(a\) be the mean of \(w\) on their union. Then
\[
 \|w-a\|_{L^2([-M,M])}^2\le\frac{21M^2}{k_*}E_R,\qquad
 \sup_{|s|\le M}|f(s)-f(0)-as|
                 \le\sqrt{\frac{21M^3}{k_*}E_R}.
 \tag{AF3}
\]
In fact the within-cell variance is twice its cell-pair
squared difference integral. For the cell means \(w_j\),
\(\sum_j(w_j-a)^2=N^{-1}\sum_{j<k}(w_j-w_k)^2\).
Cauchy–Schwarz along the chain gives coefficient
\(l(N-l)/2\le N^2/8\) on the squared difference across
edge \(l\), since \(\sum_{j\le l<k}(k-j)=Nl(N-l)/2\).
Passing to the cell integrals and counting both orders
of each adjacent pair gives coefficient \(N^2/4\).
The within-cell and neighboring-cell terms are disjoint,
on pairs with \(|s-t|\le1/2\), where \(k_f\ge k_*\).
The integral from zero to \(s\) gives the height estimate.

One can also control the slope uniformly on a smaller
interval. With the fit \(a\) taken from (AF3) on
\([-M-b,M+b]\), \(b>0\), equation (AF1) gives
\[
 \operatorname*{ess\,sup}_{|s|\le M}|w(s)-a|
 \le\sqrt{1+\Lambda^2}\left[
    \epsilon_1/\phi(0)+\|\phi\|_2\|w-a\|_{L^2([-M-b,M+b])}
                      +4\Lambda\overline\Phi(b)\right].
 \tag{AF4}
\]
Divide (AF1) by \(\int k_f(s,t)dt\ge
\phi(0)/\sqrt{1+\Lambda^2}\) and use the upper kernel bound.
This converts the variance estimate into uniform slope
control without assuming a curvature bound.

The derivative equation is the Gaussian version of the
slope linearization used for fractional minimal subgraphs.
The Gaussian kernel is integrable and the cutoff estimate
above follows directly from its second moment.
[Farina–Valdinoci, equation (3.8) and Appendix B](https://arxiv.org/abs/1706.05701)

[The corresponding height cutoff estimate (AG9)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md#a-scale-gain-on-a-stationary-binary-graph)

## Price-free Gaussian forcing and a difference-quotient option

Write \(e=\sqrt{2(1-\rho)}\), \(\sigma=\sqrt{1-e^2/4}\ge9/10\),
and use noise coordinates at a physical center \(x_0\).
Suppose the graph is an actual adjusted score tie for its
two labels at every \(|s|\le2R\). Take the ordinary label
contrast \(b=1_{A_i}-1_{A_j}\) in these coordinates, and
take its binary graph extension contrast \(b_f\).
Assume \(b=b_f\) throughout the distance-\(d\) ball about
each evaluated graph point, and let \(H=\sup_{|s|\le2R}|f(s)|\).
The conditional Gaussian score uses mean
\(\mu(x)=\rho x-e x_0/2\) and standard deviation \(\sigma\).
Differentiating its tie along \(x=(s,f(s))\) annihilates
the fixed price difference. The Euclidean score derivative
therefore satisfies (AF2) with
\[
 \epsilon_1=\sqrt{1+\Lambda^2}\left[
    \frac{e|x_0|}{2}+e^2(R+H/2+3/4)
                           +(d+1)\exp(-d^2/2)\right].
 \tag{AF5}
\]
The normal coordinate can be centered at \(f(0)\) by shifting
the physical center, so \(H\le2R\Lambda\) is always sufficient
in that frame.

Here are the kernel comparisons in (AF5). In a fixed unit
direction the mean derivative of the Gaussian of standard
deviation \(\sigma\) has \(L^1\) norm
\(\sqrt{2/\pi}/\sigma<1\). Its derivative in a second unit
mean direction has norm at most \(\sqrt2/\sigma^2<2\), by the
second moment of \(Z_i Z_j-\mathbb E Z_i Z_j\), allowing
arbitrary unit directions. The scale derivative of the
first mean derivative has norm at most \(\sqrt8/\sigma^2<4\),
because \(\mathbb E[Z_1^2(|Z|^2-4)^2]=8\) in dimension two.
Thus the directional score gradient for the same contrast
changes by at most \(2|\mu-x|+4(1-\sigma)+(1-\rho)\).
For the unit kernel at \(x\), replacing the contrast by
\(b_f\) changes that derivative by at most
\(2(d+1)\exp(-d^2/2)\). If \(d\ge1\), integrate the radial
first moment beyond \(d\). If \(d\le1\), use the unrestricted
directional first moment, which is already below the
displayed bound. Multiply by \(\sqrt{1+w^2}/2\) for the
tangent direction and half-score normalization. Since
\(4(1-\sigma)\le e^2\), this proves (AF5).
The constant prices disappear under this tangent derivative.

As one conditional quantitative example, take \(R=10^8\),
\(M=5\), \(\Lambda=10^{-6}\), \(d=20\), \(|x_0|\le1/4\)
and \(e\le10^{-23}\), with \(|f(0)|=0\).
The height allowance \(H\le200\) is compatible with (AF5).
Equations (AF3) and (AF5) give affine height error less
than \(1.4\cdot10^{-8}\) in the central interval.
In a family with fixed \(\Lambda\) and bounded centers,
\(R=e^{-1/2}\) gives order \(e^{1/4}\) on a fixed central
interval if the required collars and
\(d\ge\sqrt{8\log(1/e)}\) are available.
For a centered binary interface, \(R=e^{-2/3}\) gives
order \(e^{1/3}\) under the corresponding assumptions.
[Directed checks of constants](check_three_cell_affine_torque.py)

When only \(|F|\le\epsilon\) is available, take a centered
difference quotient \(w_h(s)=(f(s+h/2)-f(s-h/2))/h\), with
\(h>0\). Subtracting the two translated score equations
gives (AF1) with \(w_h\), forcing at most \(2\epsilon/h\)
on \([-2R,2R]\) if the original estimate holds in
\([-2R-h/2,2R+h/2]\), and kernel \(\phi(s-t)\) times the
average of \(\phi\) along the interval between the two
graph-height differences. The kernel is symmetric and
obeys the same two bounds because each interpolated
height difference is at most \(\Lambda|s-t|\).
Apply (AF2)–(AF3) to the centered average
\(h^{-1}\int_{-h/2}^{h/2} f(s+v)dv\), whose derivative
is \(w_h\) and whose distance to \(f\) is at most
\(\Lambda h/4\). With \(C=\sqrt{21M^3/k_*}\), the
resulting affine error is at most
\[
 C\sqrt{2\phi(0)}\,\Lambda/\sqrt R
       +4C\sqrt{\epsilon\Lambda R/h}+\Lambda h/4.
 \tag{AF6}
\]
For \(\Lambda,\epsilon>0\), take
\(h=(8C\sqrt{\epsilon\Lambda R}/\Lambda)^{2/3}\),
capped by the available two-sided collar width.


## A corrected torque for the weighted Gaussian stress

In the noise coordinates of (WS1), write \(W(x)=\phi_\sigma^{(2)}(x_0+ex)\)
for the midpoint weight and \(\gamma(x)=\phi_1^{(2)}(x_0+ex)\) for
the volume weight, using superscript \(2\) for the planar density.
Let \(q(x,y)\) be label disagreement, \(b=\sum_i\beta_i1_{A_i}\),
and let \(S\) be the cut stress in (WS1).
Then \(T=S+2\gamma b I\) is symmetric and satisfies
\[
 \operatorname{div}T=f^0+2b\nabla\gamma,\qquad
 f^0(x)=\int G(z)\nabla W(x+z/2)q(x,x+z)\,dz .
\]
Use the counterclockwise quarter-turn \(J\). For any pivot \(p\),
symmetry gives the ordinary torque identity
\(\operatorname{div}[TJ(x-p)]=(f^0+2b\nabla\gamma)\cdot J(x-p)\).

The midpoint force admits an exact correction. Define
\[
 V(x)=-\frac14\int G(z) z\int_0^1
       \bigl(\nabla W(x+(1/2-t)z)\cdot Jz\bigr)
       q(x-tz,x+(1-t)z)\,dt\,dz .
\]
The following identity holds in distributions:
\[
 \begin{split}
 \operatorname{div}\bigl[TJ(x-p)-V\bigr]&=g_p(x),\\
 g_p(x)&=\int G(z)q(x,x+z)\nabla W(x+z/2)\cdot J(x+z/2-p)\,dz\\
       &\quad+2b(x)\nabla\gamma(x)\cdot J(x-p).
 \end{split}
 \tag{AF7}
\]
To see this, write \(J(x-p)=J(x+z/2-p)-Jz/2\) in the
pair contribution to the ordinary torque. The second term
is antisymmetric in the ordered pair. Tested against
\(\zeta(x)\), its integral equals the integral against
\((\zeta(x)-\zeta(x+z))/2\).
Use the line integral of \(\nabla\zeta\) for this difference.
The resulting pairing is exactly that of
\(\operatorname{div}V\). The integrals are locally convergent
by Gaussian moments and \(L^\infty\) density bounds.

Put \(c=x_0+ep\), the physical pivot. The midpoint radial
relation is
\(\nabla W(m)=-(e/\sigma^2)(c+e(m-p))W(m)\),
and \(\nabla\gamma\) has the analogous formula with
\(\sigma=1\). Both radial parts disappear in (AF7).
In particular, at the physical Gaussian center \(c=0\),
the corrected torque is **exactly conserved**, even with
nonzero score prices and at nonzero noise length. If the
pivot is an actual junction away from the Gaussian center,
the source is proportional to \(e|c|\). Specifically write
\[
 W_{\max}=\sup W,\quad \gamma_{\max}=\sup\gamma,\quad
 \alpha=\sup|\nabla W|,\quad
 \Xi_R=\int_{B_R(p)}\int G(z)q(x,x+z)\,dz\,dx .
\]
Then
\[
 \int_{B_R(p)}|g_p|
 \le e|c|\left[
 \frac{W_{\max}}{\sigma^2}\left(R\Xi_R+
                 \tfrac12\pi R^2\,\mathbb E|Z|\right)
   +2\pi\gamma_{\max}\|\beta\|_\infty R^3\right],
 \tag{AF8}
\]
where \(Z\sim N(0,I_2)\). The comparison behind (WS2) gives
\(\Xi_R=O(R)\) on its stipulated scales. The displayed
bound can also be used with the directly measured
disagreement. In these coordinates
\(\alpha\le e\exp(-1/2)/(2\pi\sigma^3)\).

The local vector-valued Allen–Cahn force balance uses a
symmetric divergence-free stress and transition limits.
Here the midpoint interaction gives the additional
segment correction in the angular balance.
[Alikakos–Antonopoulos–Damialis, equations (11) and (19)](https://arxiv.org/abs/1210.0231)

[Weighted stress and force estimate (WS1)–(WS3)](THREE_CELL_NEAR_ONE.md#stress-and-its-force-density)
[Euclidean affine asymptotes (J5)–(J9)](EUCLIDEAN_THREE_CELL_JUNCTION.md#conserved-stress-and-the-three-affine-asymptotes)

## Three cut lines from force and moment

Use a circle \(\partial B_R(p)\) with outward normal \(n\),
and three disjoint interface arcs \(\Gamma_i\). Take a radius
where the distributional flux identities hold. This is
valid for almost every radius by using smooth radial cutoffs
and one-dimensional Lebesgue differentiation. Define
\[
 F_i=\int_{\Gamma_i}S n\,ds,\qquad
 M_i=\int_{\Gamma_i}\bigl(J(x-p)\cdot S n-V\cdot n\bigr)\,ds,
 \qquad
 L_i=\{y:(J(y-p))\cdot F_i=M_i\}.
 \tag{AF9}
\]
On this circle, \(J(x-p)\cdot n=0\), so the pressure tensor
makes no contribution to the torque on any arc. We also
omit it from \(F_i\), charging it explicitly in the force
balance. Suppose the remaining arcs have single-phase
depth at least \(d_g\). Write
\(P_j(d)=\mathbb E[(2+j|Z|^2)1_{\{|Z|>d\}}]\); in particular
\(P_1(d)=(d^2+4)\exp(-d^2/2)\).
The balances give
\[
 \begin{split}
 |\textstyle\sum_i F_i|&\le \delta_F:=
 \|f^0+2b\nabla\gamma\|_{L^1(B_R(p))}
   +4\pi R\gamma_{\max}\|\beta\|_\infty
   +2\pi R W_{\max}P_1(d_g),\\
 |\textstyle\sum_i M_i|&\le\delta_M:=
 \|g_p\|_{L^1(B_R(p))}
   +2\pi R\left[RW_{\max}(d_g^2+4)
                         +\alpha(d_g^2+2)/4\right]\exp(-d_g^2/2).
 \end{split}
 \tag{AF10}
\]
On a deep arc all disagreement terms in \(S,V\) vanish
for \(|z|\le d_g\). The operator norm of their remaining
integrands is bounded by the indicated radial Gaussian
moments. The force term uses (WS2) and the pressure
bound along the whole circle. There is no boundary
\(\|\beta\|_\infty R^2\) term in the torque estimate.

If \(F_1,F_2\) are independent, let \(v=L_1\cap L_2\)
and let \(s_*>0\) be the smaller singular value of the
matrix with rows \((J^{\mathsf T}F_1)^{\mathsf T}\) and
\((J^{\mathsf T}F_2)^{\mathsf T}\). Then
\[
 |v-p|\le\frac{\sqrt{M_1^2+M_2^2}}{s_*},\qquad
 \operatorname{dist}(v,L_3)
       \le\frac{\delta_M+|v-p|\delta_F}{|F_3|}.
 \tag{AF11}
\]
The second formula follows by summing the three affine
line equations at \(v\). In particular zero total force
and torque imply concurrency. The lever arm in (AF11)
multiplies one total force error and uses the vertex
distance, without extrapolating three independent angles.

If \(|\,|F_i|-A\,|\le\Delta\) for a common \(A>0\), and
\(\omega=(3\Delta+\delta_F)/A\le1/8\), the unit directions
are within angular distance \(3\omega\) of a regular
tripod, with the first force fixing its orientation.
In fact the three unit vectors \(u_i=F_i/|F_i|\)
have sum of length at most \(\omega\).
Then \(|2u_i\cdot u_j+1|\le3\omega\) and differentiating
the inverse cosine on this small interval bounds
the pair angle error by \(3\omega\).
The second and third vectors lie on opposite sides of the
first direction, since both have transverse component
of magnitude at least \(\sqrt{1-(11/16)^2}\).
The three flux lines then determine a regular tripod
with apex \(v\) and orientation fixed by \(F_1\).
In any centered bounded disk about \(v\) the line
offset error is bounded by (AF11) plus the observation
radius times \(3\omega\).

### Local calibration of an arc without angular extrapolation

Suppose an arc \(\Gamma_i\) of length at most \(\ell\)
meets an affine fitted line at \(x_i\). Its signed normal
coordinate along the arc is monotone with arclength
derivative of magnitude at least \(\nu\in(0,1]\), and both
endpoints are at normal depth at least \(D\ge1\) on their
opposite sides. Assume that in the \(d\)-neighborhood of
the arc, \(d\ge1\), the actual labels agree with the fitted
binary halfplane except in its strip of half-width \(h\le1\).
These are collar hypotheses. The bounded-window graph
estimate (AF3) can give the strip fit when the larger
binary collar and its slope are known.

Set \(W_i=W(x_i)\), \(Q_d=(d^2+4)\exp(-d^2/2)\) and let
\(\tau_i\) be the oriented reference line tangent giving
the outgoing flux. With \(a_0=\sqrt{2/\pi}\), the two
local calibrations are
\[
 \begin{split}
 |F_i-a_0W_i\tau_i|
 &\le\frac{16W_i h}{\nu}
    +\frac{90\alpha}{\nu^2}
    +2W_{\max}\ell Q_d
    +2W_i(D+5/D)\exp(-D^2/2),\\
 |M_i-(J(x_i-p))\cdot F_i|
 &\le\frac{44W_i h}{\nu^2}
    +\frac{260\alpha}{\nu^3}
    +2W_{\max}\ell^2 Q_d
    +2W_i(D^2+6)\exp(-D^2/2)
    +\frac{3\alpha}{\nu}
    +\frac{\alpha\ell}{4}(d^2+2)\exp(-d^2/2).
 \end{split}
 \tag{AF12}
\]
For the constant-weight reference, translational invariance
along the straight line and divergence zero imply
\(S_H=s_H(t)\tau_i\otimes\tau_i\), with \(t\) the signed
normal coordinate. Here \(s_H(t)\) is even and its
integral is \(a_0\) by (J8).
Using \(t\) to parametrize the arc therefore gives
the full-line force \(a_0W_i\tau_i\) and zero full-line
moment about \(x_i\). The missing normal tails are
bounded by \(|s_H(t)|\le(t^2+4)e^{-t^2/2}\).
Their unweighted and first-moment integrals give the
two terms in (AF12) with \(\exp(-D^2/2)\).

For a displacement of length \(r\le d\), the disagreement
error at either shifted endpoint contributes arclength
at most \(2h/\nu\). If at least one of the true and
reference disagreements is nonzero, the arc point is
at normal distance at most \(h+r\) from the line.
Its distance from \(x_i\) is then at most \((h+r)/\nu\).
These bounds apply to both stress terms and all segment
parameters. For the weighted-coefficient error use
\(|W(\mathrm{midpoint})-W_i|\le
\alpha(|x-x_i|+r/2)\).
With \(\psi(r)=2+r^2\), the needed radial expectations
of \(\psi\), \((1+r)\psi\), \((1+r)^2\psi\) and
\((1+r)^3\psi\) are \(4\), less than \(11\), less than \(30\),
and less than \(260/3\), respectively.
They give the strip and coefficient terms in (AF12).
For \(|z|>d\) drop the disagreement indicators and use
the arc length and \(|x-x_i|\le\ell\).
Finally the same support bound on the disagreement
controls \(\int_{\Gamma_i}|V|\) by
\(3\alpha/\nu+\alpha\ell(d^2+2)e^{-d^2/2}/4\).
This gives the remaining two moment terms.

Thus the distance of \(x_i\) to its flux line is bounded
by the second right side of (AF12) divided by \(|F_i|\).
That calibration only compares the graph to its local
fitted line on the cut. In (AF11) one uses the flux
lines directly. To compare to an independently fitted
graph line far from its own cut would still incur its
angle error times the extrapolation distance.

### Quadratic force magnitude error on a fitted arm

The equal-tension part of the angular comparison can use
a quadratic slope error. In coordinates tangent and normal
to the fitted line at \(x_i\), suppose the actual labels
agree with a binary graph of height \(g\) throughout the
\(d\)-neighborhood of the straight normal cut through
\(x_i\) of half-length \(D\). Assume \(g(0)=0\) and extend
the observed graph with \(\operatorname{Lip}(g)\le\lambda\le1\)
in these coordinates. For the unweighted Euclidean graph,
let \((A,B)\) be the total planar stress force through
the entire normal line, with positive tangential orientation.
Put \(\mathcal N(u)=\mathbb E|u-Z_1|\) and
\(\Delta_t(h)=g((1-t)h)-g(-th)\). Then
\[
 \begin{split}
 A&=2\mathbb E_H\mathcal N(g(H)-g(0))
               -\mathbb E_H H^2\int_0^1\mathcal N(\Delta_t(H))\,dt,\\
 B&=\mathbb E_H H\int_0^1\mathcal N'(\Delta_t(H))\,dt ,
 \end{split}
\]
where \(H,Z_1\) are independent standard normals.
These formulas integrate the length of the normal
disagreement interval in (J5). The identity
\(\mathbb E[Z_1|u-Z_1|]=-\mathcal N'(u)\) gives the
second formula. Since \(\mathcal N'(0)=0\) and
\(\mathcal N''=2\phi\),
\[
 |A-a_0|\le5\phi(0)\lambda^2,\quad |B|\le2\phi(0)\lambda,
 \quad
 \big|\,|(A,B)|-a_0\,\big|\le6\phi(0)\lambda^2.
 \tag{AF13}
\]
Here \(|\Delta_t(h)|\le\lambda|h|\) and the standard
Gaussian fourth moment is three. For the norm upper bound,
use \(\sqrt{x^2+y^2}\le x+y^2/(2x)\) with
\(x=a_0+5\phi(0)\lambda^2\); the lower bound follows from \(A\).

Let \(F_i'\) be the pressure-free force on the actual
short straight cut. Set \(\vartheta=\sqrt{1+\lambda^2}\).
Freezing the weight at \(x_i\) and using (AF13) gives
\[
 \big|\,|F_i'|-a_0 W_i\,\big|\le
 6W_i\phi(0)\lambda^2+66\alpha+4W_{\max}D Q_d+
 2W_i\vartheta(D/\vartheta+5\vartheta/D)
                                  \exp(-D^2/(2\vartheta^2)).
 \tag{AF14}
\]
For a displacement of length \(r\), graph disagreement
on the cut requires \(|t|\le\vartheta r\).
The weighted coefficient error is bounded by
\(2\vartheta(\vartheta+1/2)\alpha\mathbb E[r^2(2+r^2)]
\le66\alpha\).
The disagreement outside the agreement neighborhood
uses the stated \(Q_d\) tail. Integrating the normal
tail of the graph yields the last term.

If corresponding endpoints of the straight and circular
cuts can be joined in deep phases by curves of total
length \(L\) at depth \(d_0\), use the compact region
\(\Omega\) between them. The force difference is bounded
by
\[
 |F_i-F_i'|\le\|f^0+2b\nabla\gamma\|_{L^1(\Omega)}
   +2\gamma_{\max}\|\beta\|_\infty |\partial\Omega|
   +W_{\max}L(d_0^2+4)\exp(-d_0^2/2).
 \tag{AF15}
\]
Both traces can be taken on regular offsets supplied by
Fubini for the distributional identity, with bounds
uniform over the stipulated collars. Alternatively one
may pass to line traces by smoothing and taking such
offsets. The force identity for \(T\), the explicit
pressure boundary term and the cut tail on the deep
curves give (AF15).

With all cuts local, (AF14)–(AF15) replace the linear
graph mismatch term in the estimate of force *magnitudes*
by a quadratic slope bound. The directions themselves
and the intrinsic offsets continue to use the actual
fluxes. At a fixed observation radius (AF11) uses only
the lever arm of the vertex. To synchronize line
locations across a large annulus one must also compare
the force and torque fluxes of different cuts using
intervening deep paths. A mere \(R^{-1/2}\) angular fit
at a single radius would give an error of order
\(R^{1/2}\) after extrapolation. The quadratic tension
estimate prevents this particular loss when converting
measured forces to regular angles, provided the other
flux and phase-depth errors are small enough.


### Annular synchronization under uniform collar fits

The preceding estimates can be used on a family of cuts,
with a fixed pivot \(p\). Here is a sufficient conditional
annular criterion. Let \(R_*\in[R,2R]\), let \(F_i^*,M_i^*\)
be the moments at this one reference circle, and suppose
that for each regular radius \(r\in[R/4,4R]\) there are three
calibrated arcs with exactly the three outgoing label
transitions. On neighboring circles these arise from the
same three binary arms. For each arc assume that one can
join the two phase-side endpoints to the corresponding
endpoints at \(R_*\), with joining segments of total length
at most \(L\) at phase depth at least \(d_b\). Suppose the
oriented regions between the cuts lie in \(B_{5R}(p)\).
Use the same normal force and corrected torque convention
as in (AF9). Set
\[
 \begin{split}
 \eta_F &=\|f^0+2b\nabla\gamma\|_{L^1(B_{5R}(p))}
     +2\gamma_{\max}\|\beta\|_\infty(16\pi R+L)
     +W_{\max}L Q_{d_b},\\
 \eta_M &=\|g_p\|_{L^1(B_{5R}(p))}
     +L\left[5R(W_{\max}Q_{d_b}+2\gamma_{\max}\|\beta\|_\infty)
              +\tfrac{\alpha}{4}(d_b^2+2)e^{-d_b^2/2}\right],
 \qquad Q_d=(d^2+4)e^{-d^2/2}.
 \end{split}
\]
Force and torque divergence in the joining region give
\(|F_i(r)-F_i^*|\le\eta_F\) and
\(|M_i(r)-M_i^*|\le\eta_M\).
The pressure torque vanishes on the two circular pieces.
The \(\|\beta\|_\infty R\) term in the torque estimate
here charges the deep joining segments, which are
not in general circular. The pressure force is included
on the entire boundary.

Let \(a_M\) be a uniform intrinsic calibration error
from the second line of (AF12), and suppose
\(F_*\le\min_i |F_i^*|\) with \(F_*>0\).
At a fitted line crossing \(x_i(r)\), the distance to the
reference flux line \(L_i^*\) is then at most
\((a_M+4R\eta_F+\eta_M)/F_*\).
If the actual interface point is not used as the fit
anchor, add its local fitting error \(\eta_{\rm loc}\).
Let \(v\) be the intersection of the first two reference
flux lines, and take \(\delta_F,\delta_M,\omega\) on the
reference circle as in (AF10)–(AF11).
The three actual intersections lie within distance
\[
 H_R=\eta_{\rm loc}+
     \frac{a_M+4R\eta_F+\eta_M+\delta_M+|v-p|\delta_F}{F_*}
                       +3(4R+|v-p|)\omega
 \tag{AF16}
\]
of the three regular supporting lines with apex \(v\)
and common orientation. For this estimate the slopes
in the calibration error \(a_M\) are used only on the
local arcs. With (AF14), the large-radius angle term
in (AF16) uses a quadratic error in the slope relative
to the local affine fit.

If \(|v-p|\le R/8\), \(H_R\le R/32\), and the three label
transitions occur in their indicated outgoing directions
and cyclic order, the strip condition of (AG4) follows
on \(B_{3R}(v)\setminus B_{R/2}(v)\), with half-width \(H_R\).
Indeed the annulus lies in the range of measured circles
about \(p\). Each such circle meets the reference rays
once. The outgoing strip intersections are disjoint since
two supporting strips can overlap only within \(2H_R\)
of \(v\), and the circle is farther from \(v\).
The signed distance to each supporting line varies
monotonically on its outgoing strip intersection,
since there the absolute normal projection of \(x-p\)
is at most \(R/8+R/32<r\).
The actual and reference transitions lie in that same arc.
Outside them the common cyclic label order fixes agreement.
To apply the central
comparison at the shifted physical center \(x_0+ev\),
its ordinary numerical center and noise bounds must
also be met.

This criterion uses uniform geometric collars and
separated connecting phases on a full annulus. The
force-transport lever arm \(4R\eta_F\) measures an
actual flux change, of order \(eR^2\) plus pressure
and tail bounds in its radius range. It is not the
product of \(R\) with the local affine approximation
error. The necessary collar geometry for arbitrary
actual maximizers, and the uniform chart and
confinement hypotheses beyond the annulus, are open.
[Annular gluing and central pose comparison (AG3)–(AG7)](THREE_CELL_NEAR_ONE_ANNULAR_GLUING.md)
