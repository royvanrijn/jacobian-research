# Stage 74 endpoint comparison with the signed tilted moments

At \(r=197/250\), the pinned Stage 74 comparison covers every
modal amplitude \(A\le12/125\) with the previously carried
angular penalty. A second comparison retains the individual
signed tilted means and excludes two high-amplitude polar
rectangles over their entire raw-ratio range. It bounds the
aligned-arc gain itself on those rectangles.

## Contiguous low amplitudes

The preceding comparison covers \(A\le21/250\).
Use \(C=16\) from (JRT2) in the raw-square term of the same
priced comparison. The checker uses the original wide-cube
angular functional and tests all 19 closed raw-ratio
intervals in each of the following strips.

| Amplitude | Directed margin in \(d A^2\) units above |
| --- | ---: |
| \([21/250,9/100]\) | \(0.00303523\) |
| \([9/100,19/200]\) | \(0.00026820\) |
| \([19/200,12/125]\) | \(0.00059991\) |

The raw intervals subdivide \([0,71/40]\). The existing
central interval \([47/50,423/400]\) has four parts with
internal endpoints \(97/100,1,103/100\). The six central
comparisons use 30,000 radial panels. In the last two
strips only they have 360 angular panels instead of 180.
The other 13 comparisons use 8000 radial panels and
180 angular panels. Refinement changes the integration
of the angular loss while preserving its band-wide
definition. Every price is a rational with denominator
10,000. The separate extension to \(A=0.097\) failed
on raw interval \([0.97,1]\).

[Previous low endpoint](THREE_CELL_STAGE74_WIDE_ANGULAR_EXTENSION.md)
· [Centered remainder coefficient and joint raw bounds](THREE_CELL_STAGE74_FRONTIER_SWEEP.md)
· [Contiguous-strip checker](check_three_cell_stage74_c16_contiguous.py)

## Direct support of the signed feature means

At \(r=197/250\), let \(d=1-r^2\), \(z=p-p_*\),
\(dn=2y e^{-dy^2}dy\), and \(d\nu_1=w_1\,dn\).
On the pinned Stage 74 state, write \(a=Ae=\int Fz\,dn\),
\(\int z\,dn=0\), \(\int W|z|^2\,dn\le NA^2\), and
\(\theta_l A^2\le\int w_1|z|^2\,dn\le \theta_u A^2\).
Use \(F=W\varphi\), \(N=1+H^2\), and the completed modal field \(g\).
The \(W\)-norm of \(g\) is taken in the full live metric, including the flat tail.

Let \(c_j,s_j,d_j\) be the four signed coefficients, center values and
derivatives from the shaped completion and set
\(b_{ij}(z)=g_j(1/3+z_i)-s_j-d_jz_i\).
Put \(h_i(z)=\sum_jc_jd_jb_{ij}(z)\), let \(P_H\) project off the
constant label direction, and write \(D=P_M-\sum c_jd_j^2>0\).
Define the feature maps \(P,Q\) by concatenating
\[
 P(z)=
 \big((\sqrt{c_j}b_{ij})_{1\le i,j\le3},\,P_Hh/\sqrt D\big),
 \qquad
 Q(z)=\big((\sqrt{-c_4}b_{i4})_{i=1}^3,\,\sqrt D\,z-P_Hh/\sqrt D\big).
\]
The centered mean \(\mathbb E_{\nu_1} z\) makes the signed quadratic
term exactly \(|\mathbb E_{\nu_1}P|^2-|\mathbb E_{\nu_1}Q|^2\).
Set \(\mathcal K(z)=-2\sum_{ij}c_js_jb_{ij}(z)\).
This is the shaped linear feature term because \(\sum_i z_i=0\).
The first-tilt replacement and SM2, with the inherited second-tilt fee
included in \(U\), give
\[
 \frac{X_r(p)}d\le U A^2-\delta\int W|z-ga|^2\,dn
 +\alpha\bigl(P_RR-\mathbb E_{\nu_1}\mathcal K
                  +|\mathbb E_{\nu_1}P|^2-|\mathbb E_{\nu_1}Q|^2\bigr),
 \qquad \alpha=r/(2\pi).
\]

For each sign of each positive feature, use nonnegative prices
\(\eta,p_l,p_u\) and vectors \(\lambda,\beta\).
For a scalar feature \(J(z)\) its upper support is bounded by
\[
 (\eta N-p_l\theta_l+p_u\theta_u)|a|^2-2\lambda\cdot a
 +\int \max_{z\in\Delta_3-p_*}
 [ w_1J(z)+((p_l-p_u)w_1-\eta W)|z|^2+2(F\lambda+\beta)\cdot z]\,dn.
\]
Using both signs gives \(L_j\le\mathbb E_{\nu_1}P_j\le U_j\),
uniformly on the polar rectangle. The positive square is bounded by
the sum of the secants \((L_j+U_j)\mathbb E_{\nu_1}P_j-L_jU_j\).
Use \(-|\mathbb E Q|^2\le -2m\cdot\mathbb E Q+|m|^2\) for the
fixed rational negative-feature direction.
Apply the same price envelope to the resulting terminal objective.
The changes are the constant
\((U-\delta\|g\|^2)|a|^2+\alpha(|m|^2-L\cdot U)\)
and the integrand
\[
 -\delta W|z|^2+2\delta Wg\,a\cdot z+
 \alpha w_1 [P_R|z|^2+(L+U)\cdot P(z)-\mathcal K(z)-2m\cdot Q(z)].
\]
Use the previously verified lower bound on \(\delta\) from the full
stage complement.

A polar rectangle \(A_0\le |a|\le A_1\) and \(t_0\le\arg a\le t_1\)
lies inside the polygon formed by its four radial corners and the
intersection of tangents to the outer circle at the upper and lower
angles. The inner chord lies below the entire admissible inner arc.
The only nonaffine dependence on \(a\) before taking the pointwise
maximum is \(\kappa|a|^2\). Use an upper enclosure of \(\kappa\).
If this is negative, replace the quadratic by the tangent at the
polar center. The resulting bound is convex in \(a\), so use all five
vertices. The sign-support integrand is independent of \(a\) and
only its constants need evaluation at the vertices.

For the radial integral on \([0,6]\), Arb intervals enclose the
coefficients of the pointwise objective with respect to \(dy\).
After amalgamating the features its form is
\(c_2|z|^2+c_1\cdot z+c_s B(z)\), where \(c_s\ge0\), and \(B\)
is a linear combination of individual \(b_{ij}\) and \(z_i\).
Its lower Hessian is at least \(-L I\) in the centered label plane
using \(L=2(-\underline{c_2})_++\overline{c_s}\sup\|D^2 B\|\).
An operator-norm bound for \(D^2 B\) is
\(\max_i\sum_j|\gamma_{ij}|\omega_j^2\), with coefficients
\(\gamma_{ij}\) on \(b_{ij}\) and frequencies
\(\omega_j\in\{\pi,2\pi\}\).
If the mesh divides each triangle edge into \(m\) parts, each
equilateral cell has side \(\sqrt2/m\).
Barycentric interpolation of \(B+(L/2)|z|^2\) or of the whole
integrand with this quadratic added gives an upper error
\(L/(3m^2)\).
The grid vertices are bounded with dyadic floors and ceilings.
Each coefficient times each vertex factor is bounded above by the
largest of the four integer endpoint products. The explicit product
bound also covers the sum of all four factors, and Python integers
accumulate the panel maxima.

On \(y>6\), discard negative multiples of \(W|z|^2\), bound
\(|z|\le\sqrt{2/3}\), and integrate \(w_1\) and \(dn\) exactly on
the tail. For \(F(y)=P_\varphi(y)e^{-r^2y^2}-c_\varphi\),
\[
 \int_6^\infty |F|\,dn \le
 \sum_k |P_{\varphi,k}|\Gamma(1+k/2,36)
 +|c_\varphi|e^{-36d}/d.
\]
Apply the same bound to \(Wg\). The profile nonlinear terms have
uniform bounds from \(|b_{ij}(z)|\le \omega_j^2 z_i^2/2\).
The tail of \(w_1\,dn\) is \(2\Gamma(3/2,36)/\sqrt{\pi}\).

## Checked high-amplitude cells

With 10,000 radius panels and \(m=52\), the two frozen rational
witnesses give the following bounds on \(X_r(p)/(d A^2)\).
Both use the full raw range \([0,71/40]\).

| Amplitude | Direction | Upper bound |
| --- | --- | ---: |
| \([6/25,1/4]\) | \([55^\circ,60^\circ]\) | \(-0.03420183\) |
| \([1/4,2552619/10000000]\) | \([28^\circ,32^\circ]\) | \(-0.03847093\) |

These comparisons use the existing pinned fixture.
The modal directions use the centered-label basis
\((2,-1,-1)/\sqrt6\) and \((0,1,-1)/\sqrt2\).
The [complete Stage 74 cover](THREE_CELL_PROFILE_REFLECTED_JOIN_788.md)
uses the same signed support on the full remaining amplitude range.

## Low-dimensional numerical control

The full-feature proof can be combined with a weighted
moment bound in the directions that do not need explicit
secants. Let \(\Pi\) project orthogonally onto the span of
the three vectors \(P(e_i-p_*)\) from the triangle vertices.
Apply secants to the three coordinates of \(\mathbb E\Pi P\)
and use a radial reference \(z_0(y)\) for the other
coordinates. For \(J=(I-\Pi)P\), \(j_0=\mathbb E J(z_0)\),
and \(\gamma>0\) with \(\mathbb E_{\nu_1}\gamma=1\),
\[
 \big|\mathbb E J(z)\big|^2
 \le 2 j_0\cdot\mathbb E J(z)-|j_0|^2
       +\mathbb E_{\nu_1}\!\left[
           \frac{|J(z)-J(z_0)|^2}{\gamma}\right].
\]
This follows from weighted Cauchy–Schwarz. The last term
is a pointwise width cost and has the same pricing
constraints as the projected feature secants.

A finite profile pilot used a triangle mesh with 82 edge
divisions and exact antiderivatives for its piecewise
constant radial model evaluated in floating point.
All six sampled amplitude and direction combinations
had negative numerical upper values after 6 to 20
projected feature boxes. At \(A=.2\) and angle \(30^\circ\)
the maximum was approximately \(-0.05888\) in \(d A^2\)
units. At \(A=.245\) and angle \(60^\circ\) it was
\(-0.05430\). The trial using the weighted bound on
all positive features without secants had corresponding
values \(+0.13756\) and \(+0.40499\). The finite mesh
and feature range in this pilot do not justify a continuum
upper bound. The directed high-amplitude proof above uses
the full twelve feature supports.

## Replay

The checkers import the upstream live Stage 74 state on its
pinned fixture. The directed terminal quadratures were replayed
without a new cold reconstruction of the eleven-gain prefix.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_c16_contiguous.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_full_feature_control.py

[Full-feature checker](check_three_cell_stage74_full_feature_control.py)
· [Exact polar scopes and rational prices](three_cell_stage74_full_feature_control.json)
· [Stage 74 fixture](three_cell_stage74_wide_angular_verification.json.xz)
· [Signed first-tilt replacement, SM1–SM3](THREE_CELL_SIGNED_MODAL_TERMINAL.md#exact-signed-charges-and-the-modal-square)
· [Signed shaped completion](THREE_CELL_786_SHAPED_TERMINAL_BRANCH.md#the-shaped-completion)
