# Right-contact rigidity with compact additional interfaces

Let \(A\) be a balanced planar maximizer at correlation \(r\), with
\(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\). Fix \(M\ge2\).
Suppose \(A\) has locally finite perimeter and contains the three
tagged arms
\[
 X_e(t)=p+t R_{\theta_e(t)}u_e,\qquad
 t>0,\qquad
 |\theta_e(t)|\le 3/50,\qquad |t\theta_e'(t)|\le 8/25,
\]
where the \(u_e\) are the directions of a regular tripod and the
angles are \(C^1\) on \(t>0\). Let \(B\) be the labeled partition
given by the consecutive angular sectors between these arms about
\(p\). Require that the two traces of \(A\) on almost every point
of each arm agree with those of \(B\). Assume \(A=B\) almost
everywhere outside \(B_M(0)\), and let \(m=\gamma_2(A\ne B)\).

For sufficiently small \(|p|,m\) and \(1-r\), with
thresholds depending only on \(M\), the partition \(A\) is a
regular centered simplex up to rotation, relabeling and null
sets. The auxiliary \(B\) may have unequal Gaussian masses.
The argument applies to additional interfaces inside \(B_M\)
without a lower bound on their separation from the three arms.

Write \(h=\sqrt{1-r^2}\), \(\epsilon=\sqrt{2(1-r)}\), and
\(\pi_r(x,y)=\phi_{\sqrt{(1+r)/2}}^{(2)}((x+y)/2)G_\epsilon(x-y)\)
for the joint Gaussian density. Here \(G_\sigma\) is the
two-dimensional centered Gaussian density with variance
\(\sigma^2 I\), and \(\phi_a^{(2)}=G_a\). Let \(\mu_B\) be
arclength on the three selected arms and \(\mu_E\) arclength
on the remaining reduced pair interfaces of \(A\). Let
\[
 R_{EE}=\iint \pi_r(x,y)\,d\mu_E(x)d\mu_E(y),\qquad
 R_{EB}=\iint \pi_r(x,y)\,d\mu_E(x)d\mu_B(y).
\]
The trace hypothesis gives
\[
 |D(f_A-f_B)|\le 2\mu_E,\qquad
 |D1_{\{A\ne B\}}|\le C\mu_E,
\]
where \(f_A,f_B\) are the vector indicators and \(D\) is the
distributional derivative. The first estimate follows by
cancellation of the two vector jumps on the shared arms.
For the second, \(1_{\{A\ne B\}}=\sum_i|(f_A-f_B)_i|/2\),
and the absolute-value map contracts scalar variation.
The measure \(\mu_E\) is supported on \(\overline B_M\)
and is finite. Constants below that can depend on \(M\)
are denoted by \(C_M\).

## Extra-interface reserve and the mass error

Let \(E=\sum_e\int_0^\infty \phi(t)|t\theta'_e(t)|^2\,dt\),
where \(\phi\) is the standard one-dimensional normal density.
The proof of
[(SL2)–(SL4)](THREE_CELL_RIGHT_CONTACT_RADIAL_SLOPE_BUDGET.md#exact-cross-arm-hardy-bound-with-ordinary-balance)
with the additional positive surface interactions retained gives
\[
 E+h(R_{EE}+R_{EB})\le C(|p|^2+m^2).                       \tag{RI1}
\]
Here are the changes in that proof. The deviation of each mass
of \(B\) from \(1/3\) is at most \(m\). Translating by \(-p\)
adds an error at most \(C|p|\), so consecutive differences of
the angular means in \(t e^{-t^2/2}\,dt\) are \(O(|p|+m)\).
The cross-arm angular loss therefore has the same coefficient
on \(E\) as in (SL3), with its constant-phase error
\(C c_h h(|p|+m)^2\), where \(c_h=(2\pi h)^{-1}\).
The Gaussian-weighted phase estimate after a common rotation
is \(C(E+|p|^2+m^2)\). The translation errors thus cost
\(C c_h[|p|^2+|p|(m+\sqrt E)]\). The diagonal reserve absorbs the \(E\)-term in
the cross loss at the displayed angular and slope bounds.
Indeed, writing \(\Lambda=8/25\), one has
\[
 J_e(t)J_e(s)-1\ge
    \frac{\gamma_e(t)^2+\gamma_e(s)^2}{1+\sqrt{1+\Lambda^2}} .
\]
The crossing bound from (SL1) and \(J_e(t)J_e(s)\le1+\Lambda^2\)
yield a coefficient of \(c_hE\) at least
\[
           \frac{2}{1+\sqrt{1+\Lambda^2}}
                    -\frac{1+\Lambda^2}{2}> .424.
\]
Here the diagonal label-plane coefficient is two and
\(\Phi(rt/h)\ge1/2\). For the cross loss let
\(\delta_e=\theta_e-\overline\theta\) at each radius. Then
\(\sum_e|\delta_e|^2\le (8/3)(3/50)^2\) by maximizing
the variance on the angle cube. The regular frame and
\(|e^{iv}-1-iv|\le v^2/2\) give
\[
 \left|\sum_e R_{\theta_e}u_e\right|
 \le\left(\sqrt{3/2}+\tfrac12\sqrt{8/3}\,(3/50)\right)
                                     \left(\sum_e\delta_e^2\right)^{1/2}.
\]
In splitting fluctuations from constant phase means, use
Young's inequality with factor \(1+1/50\) on the fluctuation.
The coefficient of \(c_h E\) in the cross loss is then at most
\( (1+1/50)(\sqrt{3/2}+\sqrt{8/3}\,(3/100))^2/4<.415\)
by (SL3).
Each additional pair interaction in
[(LO5)](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#the-label-plane-surface-interaction)
has coefficient at least one per unordered pair, including
pairs of arcs of the same tag. The measure form of the kernel
is exactly \(\pi_r(x,y)\) against arclength. Thus the remainder
dominates a fixed positive multiple of \(R_{EE}+R_{EB}\).
Use \(\mathcal L_r(A)\le\mathcal L_r(T)\), divide by \(c_h\)
and absorb the \(|p|\sqrt E\) term to obtain (RI1).

The small-mass reserve satisfies
\[
 hR_{EE}\ \ge\
 c\min\left\{h^{-1}m^2\log(e/m),\
                      m\sqrt{\log(e/m)}\right\}
 \qquad(0<m\le1/16).                                      \tag{RI2}
\]
To see this, let \(D_0=\{A\ne B\}\), \(v=T_{\sqrt r}1_{D_0}\)
and \(P(x)=\int G_{\sqrt{1-r}}(y-\sqrt r\,x)\,d|D1_{D_0}|(y)\).
Gaussian isoperimetry for the conditional Gaussian gives
\(P\ge I(v)/\sqrt{1-r}\), where
\(I(t)=\phi(\Phi^{-1}(t))\). Differentiating the convolution and
integrating by parts gives \(|\nabla v|\le \sqrt r\,P\).
The Gaussian semigroup identity and \(|D1_{D_0}|\le C\mu_E\)
give \(\int P^2\,d\gamma_2\le C R_{EE}\). Indeed two
conditionally independent Gaussian points with conditional mean
\(\sqrt r\,x\) and variance \(1-r\), for Gaussian \(x\), have
joint density \(\pi_r\). Consequently
\[
 hR_{EE}\ge c\max\left\{
       h^{-1}\int I(v)^2d\gamma_2,\ \int I(v)|\nabla v|\,d\gamma_2
                                      \right\}.
\]
The normal tail bound gives \(I(t)^2\ge c t^2\log(e/t)\) on
\([0,1/2]\), with the continuous endpoint at zero. If
\(\int_{\{v\le1/2\}} v\,d\gamma_2\ge m/2\), apply Jensen to
\(v1_{\{v\le1/2\}}\) using the convex increasing function
\(t^2\log(e/t)\) on that interval. Otherwise
\(\gamma_2(v>t)\ge m/2\) for \(1/4\le t\le1/2\), and
\(\gamma_2(v>t)\le 4m\) since \(\int v=m\). Weighted coarea
and Gaussian isoperimetry bound the second integral below by
\(\int_{1/4}^{1/2} I(t)I(\gamma_2(v>t))\,dt\), which is at
least \(c m\sqrt{\log(e/m)}\). Both cases give (RI2).
The isoperimetric input is the classical Gaussian perimeter
inequality for sets of finite perimeter [Borell, 1975](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf).

The quotient of the right side of (RI2) by \(m^2\) is
bounded below by \(c\min\{h^{-1},m^{-1}\}\). For small fixed
\(h,m\), absorb the mass term in (RI1) using half of (RI2).
It follows that
\[
 E+h(R_{EE}+R_{EB})\le C|p|^2,\qquad
 m\le C(\sqrt h\,|p|+|p|^2).                                \tag{RI3}
\]
For the last bound, at least one of the two branches of (RI2)
is at most \(C|p|^2\). The first gives \(m\le C\sqrt h\,|p|\)
and the second gives \(m\le C|p|^2\). The weighted phase
energy of the rotated arms is now \(O(|p|^2)\), as in (SL4).

## Stress of the additional interfaces

The following planar estimate relates differences of label
functions to their derivative measures. For bounded, locally
BV vector functions \(f,g\) and fixed \(a>0\), some
\(b>a\) and \(C_a\) satisfy
\[
 \iint G_{a\epsilon}(x-y)
       |f(x)-f(y)|\,|g(x)-g(y)|\,dx\,dy
 \le C_a\epsilon^2\iint G_{b\epsilon}(x-y)\,d|Df|(x)d|Dg|(y).
                                                               \tag{RI4}
\]
In a disk \(D\), the scale-invariant planar BV inequality
\(\|f-f_D\|_{L^2(D)}\le C |Df|(D)\) follows from the
relative isoperimetric inequality by coarea and integration of
the positive and negative levels about a median. Apply it
componentwise for vectors. For \(|x-y|\le n\epsilon\) the
centers \(z\) for which \(x,y\in B_{n\epsilon}(z)\) have
area at least \(c(n\epsilon)^2\). On each such disk \(D\),
Cauchy–Schwarz and
\(\iint_{D^2}|f(x)-f(y)|^2dxdy=2|D|\|f-f_D\|_2^2\)
bound the pair integral by \(C(n\epsilon)^2|Df|(D)|Dg|(D)\).
On integrating over centers the last product has integral
at most \(\pi(n\epsilon)^2\) times the derivative pair measure
of \(\{|x-y|\le2n\epsilon\}\). For distances between
\((n-1)\epsilon\) and \(n\epsilon\), the Gaussian factor
is bounded by \(C_a\epsilon^{-2} e^{-(n-1)^2/(2a^2)}\).
Sum the resulting bounds for \(n\ge1\). The coefficient
at distance \(t\epsilon\) is at most
\(C_a\sum_{n\ge\max(1,t/2)}n^2 e^{-(n-1)^2/(2a^2)}
\le C_a e^{-t^2/(2b^2)}\) for a sufficiently large \(b\).
This is (RI4). The relative isoperimetric inequality used
here is the one for balls, with scale-independent constant
[Giusti, Theorem 1.1.9](https://link.springer.com/book/10.1007/978-1-4684-9486-0).

For either of the fixed Gaussian-measure-preserving adjoint
fields \(V\) from
[(AJ1)–(AJ3)](THREE_CELL_ADJOINT_JUNCTION_PROBE.md),
let \(F_r(U)\) denote the variation of \(h^{-1}(1-S_r)\)
at partition \(U\) in that field. In the midpoint and scaled
chord variables the stress multiplier has fixed polynomial
growth, uniformly in high \(r\), by the integral-of-\(DV\)
formula used in (SL5). The disagreement difference for \(A,B\)
is
\[
 \tfrac12|\Delta(f_A-f_B)|^2+
                \Delta(f_A-f_B)\cdot\Delta f_B ,
 \qquad \Delta f=f(x)-f(y).
\]
If \(\Delta(f_A-f_B)\ne0\), one endpoint is in \(\overline B_M\)
up to a null set. Hence the midpoint is bounded by
\(M+|x-y|/2\); the polynomial multiplier times \(\pi_r\)
is bounded by \(C_M G_{a\epsilon}(x-y)\) for a fixed \(a>1\).
Apply (RI4) to both terms and use \(\epsilon^2/h\le 2h\).
This proves
\[
 |F_r(A)-F_r(B)|\le C_M h
  \left[\iint G_{b\epsilon}\,d\mu_E d\mu_E
                       +\iint G_{b\epsilon}\,d\mu_E d\mu_B\right].
                                                               \tag{RI5}
\]

For a positive measure the Gaussian quadratic form
\(\iint G_\sigma\,d\mu d\mu\) is nonincreasing in \(\sigma\):
it is \(\|G_{\sigma/\sqrt2}*\mu\|_2^2\), and convolution
by another probability density is an \(L^2\) contraction.
On \(\overline B_{M+1}^2\), \(\pi_r\ge c_M G_\epsilon\).
Thus the first term in (RI5), including \(h\), is at most
\(C_M |p|^2\) by (RI3). For the mixed term, first restrict
\(\mu_B\) to \(\overline B_{M+1}\) and call the restriction
\(\mu_B^0\). The arms have arclength at most \(C t_0\) in
any disk of radius \(t_0\): all its radii about \(p\) lie
in an interval of length at most \(2t_0\) and each radial
arclength derivative is bounded by two. This yields
\(\iint G_\sigma\,d\mu_B^0d\mu_B^0\le C_M/\sigma\).
For \(b>1\) choose a fixed \(0<\alpha<1\) so that
\(b^{-2}=\alpha+(1-\alpha)/(2b)^2\).
By the exact Gaussian formula and Hölder,
\[
 h\iint G_{b\epsilon}\,d\mu_E d\mu_B^0
 \le C_b
 \left(h\iint G_\epsilon\,d\mu_E d\mu_B^0\right)^\alpha
 \left(h\iint G_{2b\epsilon}\,d\mu_E d\mu_B^0\right)^{1-\alpha}.
\]
The first factor before its power is \(O_M(|p|^2)\) by (RI3)
and the kernel comparison in the disk. In the second,
semigroup Cauchy–Schwarz and the two quadratic form bounds
give \(O_M(|p|)\). The mixed term is therefore
\(O_M(|p|^{1+\alpha})\).
For the omitted portion the separation from \(\mu_E\)
is at least one. The disk arclength bound and summation
over distance shells give
\(\sup_{x\in B_M}\int_{B_{M+1}^c}G_{b\epsilon}(x-y)\,d\mu_B(y)
\le C\epsilon^{-2}e^{-c/\epsilon^2}\).
Finally \(\mu_E(\mathbb R^2)\le C_M |p|/\sqrt h\):
the Gaussian weighted length of \(\mu_E\) is at most
\(\sqrt{R_{EE}}\) by Jensen under the one-point smoothing
used in (RI2), and the original Gaussian density has a
positive lower bound on \(\overline B_M\).
Together these bounds yield
\[
 |F_r(A)-F_r(B)|
 \le C_M\left[|p|^2+|p|^{1+\alpha}
                         +h^{-3/2}e^{-c/h^2}|p|\right].    \tag{RI6}
\]

## Stationarity forces the apex to the origin

Use the radius-preserving interpolation from the centered
tripod to \(B\) in (SL5). The bounds here permit a fixed
bi-Lipschitz constant. After the common rotation the phase
amplitude is at most \(3/25\). Use smooth angular bumps
supported at distance at most one radian from their
respective reference rays, with value one at the ray,
values in \([0,1]\) and derivative bounded by two. They are
disjoint and the angular Jacobian is at least \(19/25\).
The radial shear has size at most \(8/25\). Thus the angular
maps and their inverses have bounded spatial derivatives.

For the Gaussian majorant in (SL5), let \(m_0\) be the
original midpoint, \(m_\lambda\) the image midpoint,
and \(u,u_\lambda\) the original and image chords divided
by \(h\). Radius preservation before translation gives
\[
 |m_\lambda-\lambda p|^2
       =|m_0|^2+\frac{h^2}4(|u|^2-|u_\lambda|^2).
\]
Since \(|u_\lambda|\) is comparable to \(|u|\), the midpoint
and chord Gaussians are bounded by
\(C e^{-.48|m_0|^2-c|u|^2}\) for small \(h\) and \(|p|\le1\).
Use \( |m_\lambda|^2\ge .96|m_\lambda-\lambda p|^2-C|p|^2\).
The chord Gaussian absorbs the \(O(h^2|u|^2)\) term from
the midpoint. The derivative estimates, crossing strip
and radial Hölder bound in (SL5) now apply with constants
depending on the fixed bi-Lipschitz bound, using part of
the \(.48\) exponent for polynomial factors. By (RI3) the
nonlinear stress remainder is \(O(|p|^2+|p|^{4/3})\).
The mass derivative term in (AJ3) is now \(O(|p|^2+m)\).
Indeed the endpoint mass discrepancy is at most \(m\), and
the second parameter derivative along the interpolation is
\(O(|p|^2)\) as in (SL5). The microscopic adjoint bump still
has the two independent responses to \(p\) and errors
\(O(\sqrt h\,|p|)\). The stresses of \(T\) and \(A\) vanish
by stationarity under the two Gaussian-preserving fields.
Equation (RI6) controls the stress at the auxiliary endpoint
\(B\). The resulting two adjoint inequalities give
\[
 |p|\le C_M\left[|p|^2+|p|^{1+\alpha}+|p|^{4/3}
                +m+(\sqrt h+h^{-3/2}e^{-c/h^2})|p|\right].
\]
The \(m\)-term is \(O(\sqrt h\,|p|+|p|^2)\) by (RI3).
For sufficiently small \(|p|,m,h\) the right-hand
terms can be absorbed. Thus \(p=0\) and
(RI3) gives \(E=m=0\). The phases are constant and their
widths are \(2\pi/3\) by balance. This proves the claimed
rigidity.

The hypotheses still require three complete radial arms of the
specified tags and orientations. A connected central network
can have extra junctions where the tag changes along a path;
that topological statement alone does not provide these arms.
