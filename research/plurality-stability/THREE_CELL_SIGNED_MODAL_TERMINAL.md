# Direct terminal comparison with the signed first angular reserve

Fix a live relative-reserve width comparison. Use the same width law
\(p\in\Delta_3\) and \(z=p-p_*\) in its modal form and its first tilted law.
Write \(d=1-r^2\), \(H=L^2(W\,dn)\), \(\nu_1=w_1\,dn\),
\(\varphi\) for the normalized centered modal trial, \(P\) for the
orthogonal projection off this trial on the ordinary-balanced subspace,
and \(B\) for the retained centered feature operator. All the sums below
over labels use the same three widths. Use \(a=\langle z,\varphi\rangle_H\),
\(A=|a|\), \(h=Pz\), \(\beta=B\varphi\), \(G=BPB^\top\),
\(\alpha=2-\tau-\varepsilon\) and \(S=\alpha I-G\).
Azimuthal amplitudes are defined by \(v=a/A\) when \(A>0\).

## Exact signed charges and the modal square

Let \(\theta=141/200\). In the first tilted law let
\[
 R=\mathbb E|z|^2,\quad \mu=\mathbb E z,\quad V=R-|\mu|^2,\quad
 s_i=\mathbb E\sin(\pi p_i),\quad c_i=\mathbb E\cos(\pi p_i).
\]
The two first coefficients in FM1 and PT8 can be retained as
\[
 F=9/4-|s|^2-11R/4+5|\mu|^2/4,\qquad
 N=\tfrac12(3-|s|^2-|c|^2)-2V .
\]
The expression for \(N\) follows from the cosine difference identity on independent
draws from \(\nu_1\) and \(\mathbb E|p-p'|^2=2V\). In the normalization
of PT8 the total retained coefficient is \(\theta F+(1-\theta)N\).
The positive contribution only uses \(\theta H_1\) as in AP1. The
additional second-tilt positive coefficient and all already accepted
higher negative coefficients therefore retain their original scope.

Let \(f_1\) be the current scalar first gain included in the live spectral
row, and set \(\lambda=r/(2\pi)\). Replacing solely this already
subtracted scalar term by the actual PT8 charge, while using
\(W\ge W_0\) for the starting reserve, gives
\[
 \frac{X}{d}+\varepsilon\|z\|_{H_0}^2
 \le \|Bz\|^2-\alpha\|z\|_H^2
   +\lambda [f_1V-\theta F-(1-\theta)N].                 \tag{SM1}
\]
Indeed the first row update with coefficient \(f_1\) adds
\(\lambda f_1R\) to \(2\|z\|_H^2\) and adds
\(\lambda f_1|\mu|^2\) to the quadratic numerator.
For any \(f\ge f_1\) the same upper bound with \(f\) holds because \(V\ge0\).
The original live contradiction constrains the profile before applying
(SM1); in particular its amplitude and raw moment estimates remain valid
for every adverse profile.

Write \(x=S^{-1}\beta\) and \(g=\varphi+PB^\top x\).
If \(S\succeq\delta I\), \(\alpha\ge\delta>0\), then the scalar residual
operator \(\alpha I-PB^\top BP\) is at least \(\delta I\) on the
range of \(P\). The nonzero spectra of \(PB^\top BP\) and \(G\)
coincide. Direct square completion, separately in each label, gives
\[
 U=|\beta|^2-\alpha+\beta^\top Gx,\qquad
 \|Bz\|^2-\alpha\|z\|_H^2\le U A^2-\delta\|z-ag\|_H^2 .    \tag{SM2}
\]
The exact negative quadratic uses \(\alpha I-PB^\top BP\) in place of
\(\delta I\). This couples the signed angular slack to the same modal
energy that made a profile adverse.

## Small amplitudes without a partition of the sine cube

Put \(a_s=(1+\theta)/2\), \(a_c=(1-\theta)/2\),
\(\ell_s=\pi/2\), \(\ell_c=\pi\sqrt3/2\), and define the Taylor
remainders componentwise by
\[
 b_s(z_i)=\sqrt3/2+\ell_s z_i-\sin(\pi p_i),\qquad
 b_c(z_i)=1/2-\ell_c z_i-\cos(\pi p_i).
\]
Let \(B_s=\mathbb E b_s\), \(B_c=\mathbb E b_c\),
\(P_R=f+11\theta/4+2(1-\theta)\),
\(P_M=f+5\theta/4+2(1-\theta)\),
\(\Delta=P_M-a_s\ell_s^2-a_c\ell_c^2>0\), and
\[
  \mathcal K(z)=\sqrt3 a_s\sum_i b_s(z_i)+a_c\sum_i b_c(z_i),\qquad
  \zeta=-a_s\ell_s B_s+a_c\ell_c B_c .
\]
Expanding the squares at the balanced center and completing in \(\mu\) yields
\[
 fV-\theta F-(1-\theta)N
 =P_R R-\mathbb E\mathcal K(z)
     +a_s|B_s|^2+a_c|B_c|^2+|\zeta|^2/\Delta
     -\Delta|\mu-\zeta/\Delta|^2.                          \tag{SM3}
\]
Here \(\mathbb E\mathcal K(z)\) is a pointwise loss and the last squared
term is available for further price bounds.

Let \(M=\operatorname{diag}(a_s,a_c)
  +(-a_s\ell_s,a_c\ell_c)^{\otimes 2}/\Delta\).
The Taylor integral for the vector pair \((b_s,b_c)(z_i)\) and the unit
norm of \((\sin t,\cos t)\) give
\(\|(b_s,b_c)(z_i)\|\le\pi^2z_i^2/2\).
Since \(\sum z_i^4=|z|^4/2\) on the centered three-label plane,
the positive terms from the means in (SM3) are at most
\[
  C R^2,\qquad C=\frac{\pi^4}{8}\lambda_{\max}(M).
\]
This follows from the vector triangle inequality applied in the
positive definite metric \(M\).

For every \(z\) in the label triangle, the directed checker proves
\(\mathcal K(z)\ge(57/10)|z|^2\) using an equilateral grid of side
\(\sqrt2/64\) and the second derivative upper bound. On a
triangle of this mesh an upper Hessian bound \(L I\) implies a
lower function bound \(\min_v f(v)-L/(3\cdot64^2)\).
The triangles contained in the radius-\(1/4\) ball use the following Taylor inequality, valid on the entire label triangle
\[
 \frac{\mathcal K(z)}{|z|^2}
 \ge k(|z|),\qquad
 k(b)=\frac{(3a_s+a_c)\pi^2}4
     -\frac{\theta\pi^3}{12\sqrt2}\,b
     -\frac{\pi^4\sqrt{3a_s^2+a_c^2}}{48}\,b^2 ,
\]
using \(|\sum z_i^3|\le |z|^3/\sqrt6\) and the quartic identity above.

Suppose \(R\le K_0 A^2\), let \(0<A\le A_0\), and assume
\(57/10>P_R+CK_0A_0^2\). For any radius the profile
integrand in (SM2) plus \(\lambda(P_R R-\mathbb E\mathcal K+CR^2)\),
relative to its value at \(z=0\), is negative when
\(|z|>2A|g|\). This follows from
\(2\delta Ag\,v\cdot z-\delta |z|^2\le \delta|z|(2A|g|-|z|)\);
the remaining term is nonpositive by the global shape floor.
We can thus use \(b=\min(2A_0|g|,\sqrt{2/3})\) when
taking an upper bound on the pointwise maximum. Put
\[
 L(y)=\lambda\frac{w_1(y)}{W(y)}
 \big[\max(57/10,k(b))-P_R-CK_0A_0^2\big]\ge0 .
\]
The unconstrained quadratic upper envelope in \(z\) gives the sufficient condition
\[
 U<\int \frac{\delta L(y)}{\delta+L(y)}g(y)^2W(y)\,dn(y) . \tag{SM4}
\]
The all-zero modal amplitude already forces \(z=0\) in the original adverse
modal cone.

At \(r=98/125\), stage 184 before activating \(171/50\) and relative
reserve \(1/100000\), the directed check admits
\[
 f=139/50,\quad \delta=9/10,\quad K_0=38/25,\quad C\le33,\quad
 A_0=1/25.
\]
It verifies the live first gain upper bound from the first feature weight
and obtains \(R\le K_0 A^2\) from the full tilted resolvent.
The upper bound on \(U\) is below \(0.074864738\) and the charge
in (SM4) exceeds \(0.081641426\). Integration only uses \(0\le y\le6\)
with 12000 panels and drops the remaining nonnegative contribution.
To avoid a singular bound near zero, write \(g=N/W\) and evaluate the
whole density as
\[
 (g^2W)dn=8N(y)^2 e^{(2r^2-1)y^2}\,dy/Q(y),
\]
using \(W=yQ(y)e^{-r^2y^2}/4\). The cutoff in \(b\) applies on a
panel meeting zero. The low-amplitude branch independently excludes
every nonconstant adverse profile with \(A\le1/25\) at this supplied stage.

## Extension to larger amplitudes

For \(J(z)\) the Euclidean vector consisting of
\(\sqrt{a_s}b_s,\sqrt{a_c}b_c,
(-a_s\ell_s b_s+a_c\ell_c b_c)/\sqrt{\Delta}\), let
\(b=\mathbb E\|J(z)\|\). The positive square terms in (SM3) are at most
\(b^2\). On \(b\in[l,u]\) use \(b^2\le(l+u)b-lu\) and dualize the
bin constraints using nonnegative prices. To retain part of the mean
penalty, use any fixed vector \(m\) and
\[
 -\Delta|\mu-\zeta/\Delta|^2\le
      -2m\cdot(\Delta\mu-\zeta)+\Delta|m|^2 .
\]
The same pointwise triangle support then uses the signed angular
functional, negative modal squared distance, mean price, both exact
linear moment equalities and the current residual-norm upper bound.
These are simultaneous constraints on the same widths. An alternative
uses bins in \(R\) and the quadratic secants for \(CR^2\) directly.

A finite grid pilot with \(m\) restricted to the modal direction,
108 triangle divisions, ten \(b\)-bins and a finite radial quadrature,
has negative normalized proposed upper bounds at all 15 sampled
high-amplitude and direction combinations at the same stage.
It used numerical spectral and quadrature calculations and gives no
uniform high-amplitude or correlation coverage. Interval parameter
enclosures and directed validation of those price proposals are open.


## Directed example at large amplitude

For fixed \(f=139/50\) the one-variable Taylor remainder test sharpens
\(C\le33\) to \(C\le271/10\). For each \(z_i\), divide
\((b_s,b_c)(z_i)\) by \(z_i^2\) and bound its \(M\)-norm by the
continuous sine and cosine series on \(\pi z_i\in[-\pi/3,2\pi/3]\).
The largest directed upper in 12000 panels is below \(27.086434\)
after including the factor \(1/2\) from \(\sum z_i^4=|z|^4/2\).
Use \(CR^2\le C[(R_l+R_u)R-R_lR_u]\) in a raw bin.

The pointwise triangle bound treats the prices \(\xi,\eta,m\) as
fixed label vectors across the box. All terms depending on the
modal vector \(a=Av\), other than a scalar multiple of \(|a|^2\),
are affine in \(a\) before maximizing over the width. If that scalar
coefficient is negative, majorize its quadratic by its tangent at
the center vector. Then the resulting dual upper bound is convex
in \(a\). Over the polar box \(A\in[A_l,A_u]\) and
\(\omega\in[\omega_l,\omega_u]\), it suffices to check a convex
polygon's five vertices. Use the four radial corner vectors and
the intersection of the two outer-circle tangents at the angular
endpoints. The additional vertex has length
\(A_u/\cos[(\omega_u-\omega_l)/2]\) and the center direction.
The inner edge is the chord joining the two inner radial corner vectors.
Every modal vector in the polar box belongs to this pentagon.

Using that argument and directed trapezoid, whole-triangle curvature
and Gaussian tail bounds, three high-amplitude cells have strict
signed upper bounds. Their amplitude interval is
\([A_{\max}-1/2000,A_{\max}]\). Their normalized direction is
\([99/200,101/200]\), with normalized angle one corresponding to
\(\pi/3\). Their raw intervals are the sixth, seventh and eighth
zero-based bins of a ten-part subdivision of the stage's exact
upper raw bound. The three upper bounds are respectively below
\(-0.0006180,-0.0001307,-0.0001212\).
These three cells and the small-amplitude branch form a scoped
test of direct terminal absorption. Intermediate amplitudes and
other directions remain to cover for this new strategy.

[Directed checker](check_three_cell_signed_modal_terminal.py) · [Fixed stage receipt](three_cell_late_signed_sine_gains_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_signed_modal_terminal.py
~~~


## Combine direct absorption with a scalar sine update

The same oracle can certify a sine gain without relying on direct
terminal separation in every box. A counterexample to \(F\ge qV\)
within the adverse set has \(J_q=qV-F\ge0\). Let \(E\) denote
the right side of (SM1) after applying (SM2). Both \(E\) and \(J_q\)
are nonnegative on such a profile. For any fixed \(t\ge0\),
\[
 E+tJ_q
 =UA^2-\delta\|z-ag\|_H^2
       +(\lambda+t)[ f' V-\theta' F-(1-\theta')N],
 \qquad
 f'=\frac{\lambda f+tq}{\lambda+t},\quad
 \theta'=\frac{\lambda\theta+t}{\lambda+t}.
\]
Thus a strict upper below zero for any \(t\) excludes a
counterexample to the proposed sine gain on the same cell.
The algebra of (SM3), the radial metric, pointwise triangle support,
and convex modal-vector cover are unchanged. Only the two shape
coefficients and the overall angular multiplier vary.
The special case \(t=0\) is a direct adverse-profile exclusion.
This blend can be fixed independently in each cell before directed
verification. It preserves the exact sine and mean moments from one
width law. No complete hybrid cover is supplied here.
