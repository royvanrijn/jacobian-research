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


## Gaussian-weighted slope error and force on an arm

The equal-tension comparison can use the full Gaussian-weighted
slope error, so there is no need to evaluate a uniform slope tolerance
on a growing depth window. Let \(R\ge32\) and take the graph \(f\)
in (AF1)–(AF3) with \(f(0)=0\), globally extended with
\(\Lambda\le1/100\). Denote the energy bound in (AF2) by \(E_R\).
Take the single fitted slope \(a=\frac12\int_{-1}^{1}f'(s)\,ds\).
For \(1\le M\le R-1/4\), the cell variance proof of (AF3)
also bounds the full cell union \(J_M\), of length at most
\(2M+1/4\). If \(a_M\) is the mean on this union, then
\[
 |a-a_M|^2\le \tfrac12\int_{-1}^1 |f'-a_M|^2,\qquad
 \int_{J_M}|f'-a|^2
   = \int_{J_M}|f'-a_M|^2+|J_M||a_M-a|^2 .
\]
Thus \(\|f'-a\|_{L^2([-M,M])}^2\le45M^3E_R/k_*\).
Rotate into the tangent and normal coordinates of \(t=as\):
\[
 \widetilde s=(s+a f(s))/\sqrt{1+a^2},\qquad
 g(\widetilde s)=(f(s)-a s)/\sqrt{1+a^2}.
\]
The tangent coordinate derivative is at least \(999/1000\), so
this is a globally defined graph with \(g(0)=0\) and
\(\operatorname{Lip}(g)\le3\Lambda\). Since \(k_*>1/8\),
integrating \(f'-a\) between zero and \(s\) gives
\[
              |g(t)|\le20(1+t^2)\sqrt{E_R},
                   \qquad |t|\le R/4 .                   \tag{BW1}
\]
Indeed use \(M=\max(1,1000|t|/999)\) and
\(19(1000/999)^2<20\). This estimate uses one slope at every
observation radius.

Let \(r_0=R/4\) and take the constant-weight Euclidean force of
this rotated binary graph through the whole normal line.
Write its components as \(A,B\) in (AF13), with
\(a_0=\sqrt{2/\pi}\).
For \(d=g(H)-g(0)\) and
\(d_t=g((1-t)H)-g(-tH)\), use the common bound \(D(H)\) given
by \(40(1+H^2)\sqrt{E_R}\) on \(|H|\le r_0\) and
\(3\Lambda |H|\) on its complement.
The exact force formulas in (AF13), the derivative bounds for
\(\mathcal N\), and Cauchy–Schwarz give
\[
 |A-a_0|\le\phi(0)\mathbb E[(2+H^2)D(H)^2],\qquad
 |B|^2\le4\phi(0)^2\mathbb E D(H)^2 .
\]
As in (AF13),
\(\big|\,|(A,B)|-a_0\,\big|\le |A-a_0|+|B|^2/(2a_0)\).
The Gaussian sixth moment gives
\(\mathbb E[(3+H^2)(1+H^2)^2]=40\).
Integrating the tail
\(\mathbb E[(3+H^2)H^2 1_{\{|H|>r_0\}}]\)
by parts gives at most \(2\phi(r_0)(r_0^3+6r_0+6/r_0)\).
Consequently
\[
 \big|\,|(A,B)|-a_0\,\big|
 \le26000\,E_R+
   3\Lambda^2(r_0^3+6r_0+6/r_0)\exp(-r_0^2/2).             \tag{BW2}
\]
This calibration is on the magnitude of the full force and
does not need uniform small slope on a depth window.
To compare to a finite weighted straight cut, keep the last
three terms of (AF14), multiply the right side of (BW2)
by \(W_i\), and add these bounds. In those three terms use
the existing global slope bound \(\lambda=3\Lambda\); it
bounds the straight-cut tail support without being the
local small slope in the main tension estimate.
Equation (AF15) transfers the force to the circular arc.

### Direct local force and torque calibration on an arc

The same energy controls the curve-calibration error when
the actual labels agree with the extended binary graph in
the \(d\)-neighborhood of the arc, with \(1\le d\le R/20\).
Use the oriented tangent of the fitted line. Let its normal
coordinate along the arc have arclength derivative of
magnitude at least \(\nu\ge1/2\), let the crossing \(x_i\)
have graph height zero, and retain the length and endpoint
depth bounds \(\ell,D\) of (AF12).
For displacements of length \(r\le d\), a nonzero
disagreement of either the actual graph or the fitted
halfplane is possible only at arc points with
\(|\text{normal coordinate}|\le2r\).
Indeed the endpoint tangential coordinate has magnitude
at most \(2|\text{normal coordinate}|+r\), so the assertion
follows from \(|g(t)|\le3\Lambda |t|\).
At such points the displaced endpoint has tangential
coordinate of magnitude at most \(5r\le R/4\).
By (BW1), each actual/halfplane label discrepancy there
has its normal coordinate restricted to an interval
of length at most \(1000(1+r^2)\sqrt{E_R}\). After division
by \(\nu\), this bounds the arclength with a discrepancy
at each shifted endpoint.

Writing \(Q_d=(d^2+4)e^{-d^2/2}\), this yields the
following replacements for (AF12):
\[
 \begin{split}
 |F_i-a_0W_i\tau_i|
 &\le \frac{32000 W_i\sqrt{E_R}}{\nu}
          +\frac{120\alpha}{\nu^2}
          +2W_{\max}\ell Q_d
          +2W_i(D+5/D)e^{-D^2/2},\\
 |M_i-(J(x_i-p))\cdot F_i|
 &\le \frac{132000 W_i\sqrt{E_R}}{\nu^2}
          +\frac{530\alpha}{\nu^3}
          +2W_{\max}\ell^2 Q_d
          +2W_i(D^2+6)e^{-D^2/2}\\
 &\qquad+\frac{4\alpha}{\nu}
          +\frac{\alpha\ell}{4}(d^2+2)e^{-d^2/2}.
 \end{split}                                               \tag{BW3}
\]
For the discrepancy terms, the two shifted endpoints
cost total arclength \(2000(1+r^2)\sqrt{E_R}/\nu\), and
\(|x-x_i|\le2r/\nu\) gives the centered moment factor.
For \(Z\sim N(0,I_2)\) with \(r=|Z|\), the needed expectations
of \((1+r^2)(2+r^2)\) and \(r(1+r^2)(2+r^2)\)
are \(16\) and \(26\sqrt{\pi/2}<33\).
For the midpoint-weight variation,
\(|W(\mathrm{midpoint})-W_i|\le (5/(2\nu))\alpha r\);
the active arc length is at most \(4r/\nu\).
Here the expectations of \(r^2(2+r^2)\) and
\(r^3(2+r^2)\) are \(12\) and \(21\sqrt{\pi/2}<26.5\).
For the \(V\)-term, use the same active arclength to
obtain \(\alpha\mathbb E r^3/\nu<4\alpha/\nu\);
the unrestricted piece has the stated Gaussian tail.
The other tails are those of (AF12).

When the annular radius and the actual binary collar length
are comparable, one may take \(D,d\) proportional to that
radius and make all cut tails exponentially small.
The straight-cut magnitude comparison (BW2) then charges
an error of order \(E_R\), rather than the order
\(\sqrt{E_R}\) in the arc vector and intrinsic moment
comparison (BW3). This distinction matters in (AF16):
only the magnitude error enters the equal-tension angular
error multiplied by the annulus radius. With
\(E_R=O(\Lambda^2/R)\) plus a vanishing forcing error, the
resulting angle contribution is \(O(\Lambda^2)\), with a
constant independent of the collar radius or depth.
Pressure, force transport and phase depth still have
their own budgets in (AF16).

The local pose-relative bound also permits an observation
disk about any point \(p\), even if the pinned comparison
tripod has apex \(v\ne p\). Keep that fixed exterior
tripod and shift the tangential observation interval
and its first seed cell in the proof of (QJ10) and the
local pose lemma. The three slacks are nonnegative on
all neighboring edges of the shifted interval, with the
same total upper bound. The normal fiber intersections
with an off-center observation disk have length at most
\(2M\), so all clipping estimates retain their constants.
The width seed still gives \(\min(d_0,-s)\) in the
original tangent coordinate. The proof therefore gives
mismatch at most \(1460 M^2\sqrt{\mathcal J}\) on
\(B_M(p)\) relative to some translated fitted tripod.
This avoids requiring the pinned exterior apex \(v\)
to lie within a fixed microscopic distance of the actual
central tie before applying the local fit.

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

## Inverse-radius fitting on a small-slope binary collar

The nonlinear slope equation (AF1) has an inverse-radius interior estimate on the small-slope collars used in (BW1). The argument uses the one-dimensional Gaussian potential and the flux across a cut. It keeps both the forcing in the collar and the influence of the extension outside it.

Suppose \(L\ge4\), \(0<\Lambda\le1/100\), \(f\) is globally \(\Lambda\)-Lipschitz and \(|F'|\le\epsilon_1\) almost everywhere on \((-L,L)\). Write \(\eta=\epsilon_1/\phi(0)\), \(d(s)=(L-|s|)_+\), and
\[
 b(s)=\frac{\Lambda}{1+d(s)}+\eta(1+L).
\]
Then the slope \(w=f'\) satisfies
\[
 \operatorname*{ess\,osc}_{[s-1,s+1]} w\le46 b(s)
 \qquad(s\in\mathbb R).
 \tag{AF17}
\]
If also \(|F-c|\le\epsilon_0\) on the collar for a constant \(c\), the same estimate holds with
\[
 b(s)=\frac{\Lambda}{1+d(s)}
       +\frac{\min\{(1+L)\epsilon_1,\epsilon_1+2\epsilon_0\}}{\phi(0)}.
 \tag{AF23}
\]
A Lipschitz extension of an observed binary collar is sufficient in these estimates. The forcing must be the one for that extension, as in (AF5). A constant \(f\) has zero fitting error.

To prove (AF17), let \(P\) denote convolution with \(\phi\), let \(q=F'/\phi(0)\), and put
\[
 K(x,y)=\phi(y-x)\left(1-\exp\bigl(-(f(y)-f(x))^2/2\bigr)\right),
 \qquad Ew(x)=\int_{\mathbb R}K(x,y)[w(x)-w(y)]\,dy .
\]
By (AF1), \((I-P)w=q+Ew\) on the whole line in the almost-everywhere sense, with \(|q|\le\eta\) in the collar. Set
\[
 C(s)=\int_{x<s<y}K(x,y)[w(y)-w(x)]\,dx\,dy.
\]
Differentiating the cut against a compactly supported test function gives \(C'=-Ew\) in distributions. The two boundary terms come from the right and left half-lines and have the same sign after swapping \(x,y\) in one of them. The integrals are absolutely convergent since \(K(x,y)\le(\Lambda^2/2)\phi(y-x)(y-x)^2\).

The two integrable even kernels
\[
 H(t)=\phi(t)-|t|\overline\Phi(|t|),\qquad
 G_0(t)=|t|\overline\Phi(|t|)
\]
are nonnegative and have mass \(1/2\) each. For \(t>0\), \(H'(t)=-\overline\Phi(t)\), and the jump of \(H'\) at zero is \(-1\). Thus \(-H''=\delta_0-\phi\) and \((I-\partial^2)H=\delta_0-G_0\). For \(z=H*w\), it follows that \(\|z\|_\infty\le\Lambda/2\), \(z''=-q+C'\), and
\[
 J:=(I-\partial^2)z=z+q+Ew=(\delta_0-G_0)*w .
 \tag{AF18}
\]
The inverse measure \(S=\sum_{n\ge0}G_0^{*n}\), where the zeroth term is \(\delta_0\), is positive and satisfies \(w=S*J\). Iterating the last equality in (AF18) proves this directly, with remainder at step \(n\) bounded by \(2^{-n}\Lambda\). For a standard normal \(Z\), \(\int |t|G_0(t)\,dt=\mathbb E|Z|^3/3\), so
\[
 \int (1+|t|)\,dS(t)\le 2+\frac43\mathbb E|Z|^3<5.
 \tag{AF19}
\]

Let \(V(s)=\operatorname*{ess\,osc}_{[s-1,s+1]}w\) and \(\mathcal M=\sup_s V(s)/b(s)<\infty\). The weight obeys \(b(s+u)\le(1+|u|)b(s)\). If \(x\le s\le y\), subdividing the segment from \(x\) to \(y\) into at most \(1+(y-x)/2\) subsegments of length strictly less than two gives
\[
 |w(x)-w(y)|\le \mathcal M b(s)(1+y-x)(1+(y-x)/2).
\]
This holds outside a single null set of endpoints. To see it, discard the exceptional sets for the essential extrema on the countably many intervals of radius one with rational centers. The intermediate subdivision points can be chosen in the remaining full-measure set. At each step choose rational centers approaching the midpoint and use continuity of \(b\). The same estimate applies when \(s\) is either endpoint. Consequently
\[
 \begin{split}
 |Ew(s)| &\le 3\Lambda^2\mathcal M b(s),\\
 |C(s)| &\le 3\Lambda^2\mathcal M b(s).
 \end{split}
 \tag{AF20}
\]
The constants are bounded respectively by \(\tfrac12\mathbb E[Z^2(1+|Z|)(1+|Z|/2)]<3\) and \(\tfrac14\mathbb E[|Z|^3(1+|Z|)(1+|Z|/2)]<3\). For the second, the set of left endpoints of a cut-crossing displacement of length \(h>0\) has length \(h\).

For \(d=d(s)>2\), average \(z'\) on \([s-d/2,s+d/2]\), which lies inside the collar. Its mean has absolute value at most \(\Lambda/d\). The relation \(z''=-q+C'\) implies that \(z'-C\) has variation at most \(\eta\) times distance there. The mean distance from any point of \([s-1,s+1]\) to the averaging interval is at most \(1+d/4\). Alternatively, the primitive \(z'-C+F/\phi(0)\) is constant throughout the collar, so the variation of \(z'-C\) there is at most \(2\epsilon_0/\phi(0)\) if the additional hypothesis holds. The smaller of the two resulting bounds on the deviation from the mean is bounded by the forcing term of (AF23). On the averaging interval \(b\le2b(s)\). Thus on \([s-1,s+1]\) one has \(|z'|\le(5/2+12\Lambda^2\mathcal M)b(s)\), using \(\Lambda/d\le(3/2)b(s)\). Equation (AF18) bounds the essential oscillation of \(J\) there by \((7+36\Lambda^2\mathcal M)b(s)\). When \(d\le2\), the global bound \(\|J\|_\infty\le3\Lambda/2\) from (AF18) bounds that oscillation by \(9b(s)\). Apply the inverse measure \(S\) to these oscillation bounds and use (AF19) and \(b(s-t)\le(1+|t|)b(s)\). This yields \(\mathcal M\le45+180\Lambda^2\mathcal M\), hence \(\mathcal M<46\).

### Force magnitude at the improved fitting rate

Take \(L=2R\), \(R\ge32\), center the height at \(f(0)=0\), and set
\[
 A_R=\frac{\Lambda}{1+R}+\frac{\epsilon_1}{\phi(0)}(1+2R),
 \qquad
 a=\tfrac12\int_{-1}^{1}w(s)\,ds .
\]
When the additional hypothesis of (AF23) holds, use its forcing term in \(A_R\) in place of \((1+2R)\epsilon_1/\phi(0)\).
For \(|s|\le R\), chaining (AF17) to \([-1,1]\) gives \(|w(s)-a|\le23A_R(|s|+3)\) almost everywhere, because \(b\le A_R\) throughout \([-R,R]\). Integration gives
\[
 |f(s)-a s|\le23A_R(s^2/2+3|s|),\qquad |s|\le R .
 \tag{AF21}
\]
Use the rotated graph \(g(t)\) from (BW1). Its tangent coordinate derivative is at least \(999/1000\), and \(\operatorname{Lip}(g)\le3\Lambda\). For \(|t|\le R/4\), the inverse coordinate satisfies \(|s|\le(1000/999)|t|<R\). Inserting this in (AF21) and using \(2|t|\le1+t^2\) gives \(|g(t)|\le47A_R(1+t^2)\).

Let \((A,B)\) be the full constant-weight force of this rotated graph as in (AF13). With \(r_0=R/4\), use \(94A_R(1+h^2)\) for the displacement bound on \(|h|\le r_0\) in the proof of (BW2), and \(3\Lambda |h|\) outside. For a standard normal \(Z\), \(\mathbb E[(3+Z^2)(1+Z^2)^2]=40\). Since \(\phi(0)<2/5\), the resulting bound is
\[
 \big|\,|(A,B)|-\sqrt{2/\pi}\,\big|
 \le142000 A_R^2
  +3\Lambda^2(r_0^3+6r_0+6/r_0)\exp(-r_0^2/2).
 \tag{AF22}
\]
The straight-cut comparison uses (AF22) in place of (BW2), with the other three terms of (AF14) and the transfer (AF15) as before. In the annular estimate (AF16), the contribution of the full-line binary force magnitude to the outer-radius angle term is therefore of order \(R A_R^2\) when the other geometric data and weights are controlled. In the unforced case this is of order \(\Lambda^2/R\).

For the example following (AF5), the same collar with \(R=10^8\) gives \(\epsilon_1<1.26\cdot10^{-24}\) and affine height error less than \(6.8\cdot10^{-12}\) on \([-5,5]\) by (AF21). This uses \(\phi(0)>39/100\) and \(21\exp(-200)<10^{-80}\).

### The score tie bounds the forcing and its primitive

For an actual Gaussian stationary collar take \(\epsilon_1\) from (AF5). Use \(d_{\mathrm{bin}}\) for its binary agreement radius. The half-score of the actual contrast, evaluated on the graph, is constant by the adjusted score-tie equation. Relative to the half-score of its Euclidean binary extension, the pointwise error is bounded on \([-2R,2R]\) by
\[
 \epsilon_0=\frac{e|x_0|}{4}
        +e^2(R/2+H/4+1/2)+\exp(-d_{\rm bin}^2/2).
 \tag{AF24}
\]
For the translation contribution compare means \(x\) and \(\rho x-e x_0/2\) at the same Gaussian standard deviation \(\sigma\ge9/10\). The derivative in a unit direction has \(L^1\) norm \(\sqrt{2/\pi}/\sigma<1\). With the half-score factor this costs at most \(e|x_0|/4+e^2(R/2+H/4)\). For the variance contribution, the derivative of the planar Gaussian density with respect to its standard deviation \(v\) has \(L^1\) norm \(\mathbb E||Z|^2-2|/v\le2/v\) for standard planar \(Z\), by the variance of \(|Z|^2\). Integration from \(\sigma\) to \(1\), the half-score factor and \(1-\sigma\le e^2/4\) give a cost below \(e^2/2\). The contrast functions differ by at most two and agree to depth \(d_{\rm bin}\). Replacing the contrast at the Euclidean mean and variance therefore costs at most the two-dimensional Gaussian tail in (AF24). This proves the primitive hypothesis of (AF23) with the actual constant half-score.

With \(H\le2R\Lambda\), the two score bounds give a fitting error on fixed central windows of order
\[
 \frac{\Lambda}{R}+e|x_0|+e^2R+(d_{\rm bin}+1)\exp(-d_{\rm bin}^2/2).
\]
For example, assume \(e\le10^{-8}\), \(|x_0|\le1/4\), \(R=e^{-1}\) and \(d_{\rm bin}\ge\sqrt{8\log(1/e)}\), as well as (AF17)'s slope bound. The inequality \((d_{\rm bin}+1)\exp(-d_{\rm bin}^2/2)\le2e^2\) follows by maximizing \((d+1)\exp(-d^2/4)\) for \(d\ge0\). Equations (AF5) and (AF24) give \(\epsilon_1<1.136e\), \(\epsilon_0<.568e\) and \(A_R<6e\). Thus the height error on \([-5,5]\) is below \(3800e\), and the force magnitude bound (AF22) is at most \(5.2\cdot10^6 e^2\) plus the displayed Gaussian tail. For the finite weighted straight cut, multiply this full-line bound by \(W_i\) and keep the last three terms of (AF14). The contribution of the full-line bound to the annular angle term times radius is now of order \(e\) at this choice of \(R\).

These conclusions need actual collars of the indicated lengths. The inputs for flux transport, common label order and uniform launch into the terminal chart are separate. The annular minimal-hypersurface theorem of Fernández-Real, Florit-Simon and Serra uses scale-by-scale connectedness, local curvature control and relative flatness in dimension at least three. Its inward and outward scale terms concern the local minimal graph equation. Here the cut flux and the Gaussian convolution give the two contributions directly.
[Fernández-Real, Florit-Simon and Serra, Theorem 2.2](https://arxiv.org/html/2605.11110v1#S2)
