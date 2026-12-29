# Angular centres and a continuous comparison for three colours

Use the planar notation of [AHL1–AHL3](THREE_CELL_ANGULAR_HEAT_LOSS.md)
and [WAP1](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md).
A genuine colouring \(F\) has widths \(p(R)\), \(C=C(p)\) denotes
individually centred arcs, and \(L_r=S_r(C)-S_r(F)\).
The gain to beat is \(X_r=S_r(C)-S_r(\text{tripod})\).
Write \(H_t=P_{\exp(-t)}\), \(T=T_r=-\tfrac12\log r\),
\(U(t)=H_t C\), \(f(t)=H_t F\), and \(v(t)\) for the decreasing
angular quantiles of \(f(t)\). Angles are in radians with uniform
probability \(\sigma\), \(u=|\theta|/\pi\) for the centred functions,
and \(d\mu=R\exp(-R^2/2)dR\).

We give two ways to keep the directions of the same three colours.

* MC1–MC3 charge a first angular moment of the original colouring
  and the spatial derivatives of its smoothed scores **additively**.
  The necessary test (10) uses the prescribed widths and one triple
  of bounded planar vector fields on the radius line. It needs no
  original angular sets or unknown sorted scores. It allows arbitrary
  measurable widths, including pure sections. The benchmark calculation
  leaves a positive part of the continuous cost unused.
* MC4–MC5 retain the actual motion of the centres. At a nonsimplex
  maximizer every open interval of smoothing times carries a strictly
  positive cost from centre motion alone. At equal widths this method
  recovers the full compatible second variation, including the
  translation coefficient.
* MC6 gives a common limiting curve for all correlations on a
  compact band. At small width error a single comparison controls
  the deficits at every rate, even for angular errors concentrated
  on exceptional radii.

The general comparison \(L_r>X_r\) away from tripods is open. In
particular, strict positivity of one term gives no lower bound on
its ratio to a positive \(X_r\).

## MC1. Removing one common moment without losing the flow

For \(0<q<1\) set
\[
 j_q=\frac{q}{(1-q^2)^2},\qquad
 b_q(R)=R\exp\!\left(-\frac{q R^2}{2(1-q)}\right),\qquad
 J_q(x,y)=j_q b_q(R)b_q(S)\cos(\theta_x-\theta_y).
\]
Use the same notation for an integral kernel and its operator
relative to standard Gaussian measure. Put
\[
 a_i(R)=\int e^{\mathrm i\theta} F_i(R,\theta)d\sigma,\quad
 A_i(R)=\sin(\pi p_i(R))/\pi,\qquad
 D_r(a)=j_r\sum_i\left[\left(\int b_r A_i d\mu\right)^2
                  -\left|\int b_r a_i d\mu\right|^2\right].
\]
The term \(D_r(a)\) is the loss for \(J_r\). Always \(\sum a_i=0\)
and \(|a_i|\le A_i\). This is the rank-one extraction of
[GAC1](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac1-the-first-mode-comparison-before-pairwise-relaxation).
Indeed \(\partial_z K_q(R,S,z)\ge j_q b_q(R)b_q(S)\) by
\(2RS\le R^2+S^2\). Thus \(P_q-J_q\) still has increasing angular
kernel, with \(z=\cos(\theta_x-\theta_y)\).

Choose a time \(0<h<T\) and set, for \(0\le t\le h\),
\[
 q_t=r e^{2t},\qquad
 \beta_t=\left(\frac{\tanh(T-h)}{\tanh(T-t)}\right)^2,\qquad
 M_t=P_{q_t}-\beta_t J_{q_t}.
\]
There is an exact transport identity
\[
                   M_t=H_{h-t}M_h H_{h-t}.                    \tag{1}
\]
To see this, integrate the linear function times a Gaussian
\(b_q(R)e^{\mathrm i\theta}\) at correlation \(l\), completing the square.
Its image is \(l((1-q)/(1-ql^2))^2 b_{ql^2}(R)e^{\mathrm i\theta}\).
Apply on both sides of \(J_{q_h}\), with \(l=e^{t-h}\), and use
\((1-q_t)/(1+q_t)=\tanh(T-t)\).

Let \(B_i\) be the positive measures in AHL1 and set
\(W_i=-\partial_u H_{2T-t}C_i\). Write
\[
 W_i^*=-\partial_u M_t U_i(t),\qquad
 Z_i^*=-\partial_u H_{h-t} M_h v_i(h).
\]
Then
\[
\begin{split}
 L_r={}&\beta_0 D_r(a)+\langle v(h),M_hv(h)\rangle
                     -\langle f(h),M_h f(h)\rangle\\
      &+\sum_i\int_{0<t<h}(W_i^*+Z_i^*)\,dB_i,\\
 W_i^*&\ge (1-\beta_t)W_i,\qquad Z_i^*\ge0.                  \tag{2}
\end{split}
\]
The middle difference is nonnegative by circular rearrangement on
every radius pair and layer. For kernels of either sign subtract
their angular minimum first, since circular means agree. Convolution
of centred decreasing functions with these increasing kernels keeps
the same angular order. This also proves the two weight inequalities
by writing \(M_t=(1-\beta_t)P_{q_t}+\beta_t(P_{q_t}-J_{q_t})\).
Use (1) at zero and subtract and add the sorted quadratic form at
\(h\). The remaining pairing is that of \(U(h)-v(h)\) with
\(M_h(U(h)+v(h))\). Apply AHL1 (2), adding harmless constants to
the bounded terminal scores to make them nonnegative. This proves
(2). Simply applying two separate lower bounds to \(L_r\) would
not justify adding them.

## MC2. A comparison using only widths and transported moments

The following replaces the unknown derivatives of the sorted scores
in a part of (2) by derivatives of \(U\), which are known from \(p\).
For background on conditional transverse derivatives see
[Burchard, Lemma 5.1](https://www.math.utoronto.ca/almut/preprints/steiner.pdf)
for Steiner symmetrization of nonnegative Sobolev functions on
Euclidean fibres. Here the fibres are circles. We use regular
levels directly as in AHL2, keeping the error between two heat flows.

Put \(g_i=-\partial_u U_i\), \(L_R=\partial_{RR}+(1/R-R)\partial_R\)
and let \(\nabla\) denote the physical gradient, so its angular
component on centred scores is \((\pi R)^{-1}\partial_u\) up to sign.
Define scalar functions of \(t,R\)
\[
 \begin{split}
 D&=\tfrac12\int_0^1 |U-v|^2du,\\
 E&=\int|\nabla f|^2d\sigma+
      \int_0^1\left(|\nabla U|^2-2\nabla U\cdot\nabla v\right)du.
 \end{split}
\]
Use sums over the three labels in both lines. The exact local balance
as measures in \(t,R\) is
\[
           (\partial_t-L_R)D+E=\sum_i\int_0^1 g_i\,dB_i .     \tag{3}
\]
On the left use \(dt\,d\mu\) as in AHL1. For the proof expand \(D\),
replacing the sorted square by the actual square. The two squares
evolve by the heat equation with their Dirichlet terms. For the
cross product use \((\partial_t-{\cal L})v_i=-\partial_u B_i\)
from AHL1 (1). Equivalently test that identity for the primitive
after subtracting its linear interpolation at the two endpoints,
using \(g_i\) times a smooth compact test of \(t,R\). Integration
in rank gives the cross term and the indicated sign. The linear
interpolation evolves by radial heat flow. The rank cutoffs have
vanishing errors as in AHL1 since the adjusted primitive and \(g_i\)
both vanish linearly at the endpoints. All first derivatives used
here exist weakly on compact interior time and radius bands.
Sorting is a contraction in the uniform norm for changes of radius
or time. In rank the derivative bound on a nonconstant analytic
circle follows from the two traversals of each regular value and
the uniform bound on the angular derivative. The finitely many
critical values cause no jump in the continuous quantile.

### A joint test on three scores and their derivatives

Here is a precise relaxation that can be used without knowing \(F\).
Allow any measurable \(a\) satisfying the caps and closure above.
Let \(m_i(t,R)=H_t^{(1)}a_i(R)\), where the radial operator is
defined by
\[
 H_t[a_i(R)e^{\mathrm i\theta}]=m_i(t,R)e^{\mathrm i\theta}.
\]
In each row \(t,R\) use a probability law for \(Y\) uniform on the
unit circle, three individually uniform ranks \(u_i\), and real
triples \(z,d,e\). Require
\[
\begin{gathered}
 z\in\Delta_3,\quad\sum_i d_i=\sum_i e_i=0,\qquad
 \mathbb E z_i=H_t p_i(R),\quad\mathbb E d_i=\partial_R H_t p_i(R),
 \quad\mathbb E e_i=0,\\
 \mathbb E[Y(z_i,d_i,e_i)]
       =(m_i,\partial_R m_i,-\mathrm i m_i/R).                \tag{4}
\end{gathered}
\]
The same \(a\) must work in every row and at every time. One may
impose the further requirement that \(z_i\) is nonincreasing in
its own rank, meaning its joint law with \(u_i\) is supported on
a decreasing relation.

For this law use the two nonnegative costs
\[
 \begin{split}
 D_* &=\tfrac12\mathbb E\sum_i |z_i-U_i(t,R,u_i)|^2,\\
 E_* &=\mathbb E\sum_i\left[
   (d_i-\partial_R U_i(t,R,u_i))^2+
   (|e_i|-g_i(t,R,u_i)/(\pi R))^2\right].
 \end{split}                                                 \tag{5}
\]
For the actual law take \(Y=e^{\mathrm i\theta}\),
\(z=f,\ d=f_R,\ e=f_\theta/R\) and use the ranks of the three
scores at that angle. Formula (4) follows by rotation invariance,
differentiation and angular integration by parts. Take an auxiliary
uniform rank for a globally radial label, which then also has
\(U_i=f_i\). Other constant circles can be discarded at each time
as in AHL2. This gives
\[
                         D_*=D,\qquad E_*\le E.
\]
Indeed the conditional mean of \(d_i\) at its rank is
\(\partial_R v_i\), and the conditional mean of \(|e_i|\) is
at least \(|\partial_u v_i|/(\pi R)\) by the boundary count in
AHL2. The sign of the latter cross term is essential.

### Continuous weights

For (6)–(11) assume \(.9335\le r<1\). Take a smooth nonnegative \(\phi(t,R)\) supported in a compact
subinterval of \(0<t<h\), bounded with bounded derivatives, radial
and smooth at zero. Put \(\psi=(\partial_t+L_R)\phi\).
An admissible cost in units of \(W_i\,dB_i\) is
\[
 k(t)=C_0(t)\sup_R\frac{\phi(t,R)}{b(t,R)}
   +\frac12\int_t^h C_0(l)\sup_R\frac{\psi_+(l,R)}{b(l,R)}\,dl,\quad
 b(t,R)=H_{h-t}\big[\exp(-R^2/2)\big],\quad
 C_0(t)=e^{2(T-t)}
  \left(\frac{1-e^{-2(2T-t)}}{1-e^{-2t}}\right)^2 .           \tag{6}
\]
Assume the displayed costs finite. For example
\(\phi(t,R)=a_0(t)b(t,R)\) gives the two suprema \(a_0,(a_0')_+\).
No increments in a radial partition enter this expression.

Indeed \(b(t,R)g_i\le C_0(t)W_i\) throughout \(.9335\le r<1\).
Compare the angular derivatives of the two arc convolutions as
in AHL3 (8), completing the square in the **source** vector.
The exponential factor is at most \(\exp(\tanh(T-t)R^2/2)\).
The radial Gaussian \(b\) has prefactor at most one and precision
\(e^{-2(h-t)}/(2-e^{-2(h-t)})\ge r/(2-r)>\tanh T\).

Testing (3) and integrating by parts gives
\[
 \mathcal I=\int_{0<t<h}(\phi E_*+\psi_- D_*)\,dt\,d\mu
        \ \le\ \sum_i\int_{0<t<h} k(t)W_i\,dB_i               \tag{7}
\]
for the actual laws. In fact the right side before estimation is
\(\sum\int\phi g_i\,dB_i+\int\psi_+D\,dt\,d\mu\). For the second
term write \(P_i(t,R,u)=\int_0^u(U_i-v_i)dz\ge0\), by upper-set
rearrangement as in AHL1. Since \(v_i\) decreases,
\[
 2D\le\sum_i\int_0^1 g_i P_i\,du,\qquad
 \sum_i\int W_i(t) P_i(t)\,du\,d\mu
          =\sum_i\int_{0<l<t} W_i(l)\,dB_i .
\]
The last equality is AHL1 (2) with terminal score \(H_{2T-t}C_i\).
This gives exactly the second term of (6) by Tonelli. To remove
spatial cutoffs in (3), \(D=O(R^2)\) near zero by equality of the
means and the heat gradient bounds, and \(D\) is bounded at
infinity. This controls the derivative terms of the cutoffs as in
AHL1. The estimates on the right and \(E\ge0\) justify the limit.

## MC3. Simultaneous tests throughout the remaining interval

For \(r<s<1\) set
\[
 a_s'=(s-r)/(s+r),\quad c_s=(s/r)((1-r^2/s)/(1-s))^2,\qquad
 m_s^*(x)=\left(\frac{(1-a_s')x_+}{2c_s}\right)^{1/(1-a_s')}.
\]
Take any finite positive measure \(\eta\) supported on higher rates
with \(T_s<h\). Impose
\[
 k(t)+\eta\{s:t<T_s\}\le 1-\beta_t\qquad (0<t<h).            \tag{8}
\]
For the actual laws of **any** colouring,
\[
 L_r\ge\beta_0 D_r(a)+\mathcal I+\int m_s^*(L_s)d\eta(s).      \tag{9}
\]
Indeed AHL3 (7)–(8) give
\(\sum_i\int_{0<t<T_s}W_i\,dB_i\ge m_s^*(L_s)\).
Integrate and apply (2) and (7). This shares every early time
interval among all tests. Nonzero weights can always be used
on compact subintervals inside \(0<t<h\) by scaling a smooth
bump in (6) and taking sufficiently small masses in (8).

At a worst ratio, one field \(a\) and one measurable family of
laws (4) must satisfy, for **all** choices obeying (8),
\[
 \boxed{\quad X_r\ge\beta_0 D_r(a)+\mathcal I+
                         \int m_s^*(X_s)d\eta(s).\quad}        \tag{10}
\]
Indeed write \(L_r=X_r-\delta N_r,\ L_s\ge X_s-\delta N_s\)
as in WAP1. The functions \(m_s^*\) have Lipschitz constant at
most one on \((-\infty,1]\), \(N_s\le N_r\), and \(\eta\) has
mass at most one by letting \(t\downarrow0\) in (8).
A lower bound on the right can use the infimum over these fields
and laws, with no assertion of attainment. In particular the
derivative test and the moment term are still present for a
slowly growing gain when one sets \(\eta=0\).

### The terminal slope on the same field

At \(t=T\) there is a further test for these laws. Write
\(\dot g_i=\partial_t g_i(T)\) and
\(P_i^0=\int_0^u U_i(T,R,z)dz-u H_Tp_i(R)\).
For any real \(\lambda,\xi\ge0\), it is necessary that
\[
 \int(E_*+2\xi D_*)(T,R)d\mu
 \le -r X_r'+\lambda X_r+
   \sum_i\int[(\xi-\lambda)g_i(T)-2\dot g_i]_+ P_i^0\,du\,d\mu.
                                                                  \tag{11}
\]
Here the derivative fixes the original widths. In fact the heat
energy identity gives
\(\|\nabla f(T)\|_2^2-\|\nabla U(T)\|_2^2=-rL_r'\).
The remaining contribution to \(\int E\,d\mu\) is
\[
 2\langle\nabla U,\nabla(U-v)\rangle
       =-2\langle\dot U,U-v\rangle
       =-2\sum_i\int\dot g_i P_i\,du\,d\mu .
\]
These integrations by parts are legitimate since the sorted
scores have bounded radial and physical angular derivatives at
positive time as in MC2. The generator on \(U\) grows at most
linearly. At this time \(0\le P_i\le P_i^0\),
\(2D\le\sum_i\int g_i P_i\,du\), and
\(\sum_i\int g_i P_i\,du\,d\mu=Q_r\le L_r\) by AHL1 (3).
Use \(L'_r=X'_r-\delta N'_r\ge X'_r\) and \(L_r\le X_r\).
This proves (11). The term \(-rX_r'\) retains the slope with its
sign. The remaining positive-part integral is evaluated entirely
on centred scores.

### A finite-amplitude check

Use the [refined obstruction and the ordinary first harmonic](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md#the-refined-witness-and-a-shared-radial-correction)
at \(r=.9613\). On its whole segment \(p=b+\tau(p_{\rm ref}-b)\),
\(b=\mathbf1/3,\ 0<\tau\le1\), the rank-one term satisfies
\(D_r(a)>1.65\cdot10^{-6}\tau^2\) for any actual colouring.
Indeed at unit amplitude the directed lower bound for this
extraction is \(2.21155\cdot10^{-6}\), with the shared moment
margin above \(1.0282\). The amplitude argument of
[WAP4](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md#wap4-from-one-amplitude-to-a-whole-ray)
applies with the original scale \(1-r\). Its proof uses only the
angle bound and margin once the rank-one kernel is chosen, giving
the factor \(3\tau^2/4\). By WAP5,
\(X_r<4.55\cdot10^{-8}\tau^2\). Taking \(h=4T/5\) gives
\(\beta_0\ge1/25\) by concavity of \(\tanh\). Thus (9) gives
\[
 L_r-X_r>2\cdot10^{-8}\tau^2+\mathcal I+
                   \int m_s^*(L_s)d\eta(s)
\]
for all admissible tests. We may include a small positive mass at
\(.97\) since \(r^4<.97^5\). This checks that the comparison
still works after reserving an interval for centre motion and
higher rates. WAP5 gives a larger numerical margin when used
separately. For arbitrary profiles (10)–(11) remain necessary,
without a claim that the relaxed laws always violate them.

## MC4. Cost of moving the same angular centre

There is a complementary way to keep phase information in (2).
For a regular rank of a nonconstant circle let
\[
  M_i(t,R,u)=\int_{\{f_i>v_i(t,R,u)\}} e^{\mathrm i\theta}\,d\sigma.
\]
Set \(M_i=0\) on constant circles. At every time and almost every radius,
\[
 \int_0^1 |v_{i,u}| M_i\,du=m_i(t,R),\qquad \sum_i m_i=0.       \tag{12}
\]
This follows by integrating the superlevels, including zero moment
for any constant baseline. In particular these first moments must
be propagated from the *same* \(a\) as in (4).

Suppress the label and put \(n=\#\{\theta:f=v\}\). The regular
density of \(B\) from AHL2 (4) satisfies
\[
 \frac{B}{|v_u|}\ \ge\
 \frac{|M_R|^2}{1-|M_u|^2}
 +\frac1{R^2}\left[
     \max\left(\frac{n^2}{4\pi^2},\frac{|M|^2}{1-|M_u|^2}\right)
                 -\frac1{\pi^2}\right].                       \tag{13}
\]
Indeed \(M_u=\mathbb E[Y\mid v]\), and
\(|v_u|M_R=\mathbb E[Y(f_R-v_R)\mid v]\) by differentiating
the upper set. Also \(\mathbb E[f_\theta\mid v]=0\) and
\(\mathbb E[Y f_\theta\mid v]=-\mathrm i |v_u| M\) by angular
integration by parts. The denominator is strictly positive
since the boundary contains distinct points. Apply conditional
Cauchy–Schwarz after centring \(Y\), and use
\(\mathbb E[|f_\theta|\mid v]=n|v_u|/(2\pi)\).

On any chart with exactly two ends, write them locally as
\(c(t,R,u)\pm\pi u\) for a lifted centre in radians. Then
\[
 B=|v_u|\,
     \frac{c_R^2+(c_u/(\pi R))^2}{\pi^2-c_u^2}.                \tag{14}
\]
Here and in (13) use density relative to \(dt\,d\mu\,du\).
In fact \(f_\theta^\pm=v_u/(c_u\pm\pi)\), so
\(|c_u|<\pi\) and
\(\mathbb E[f_\theta^2\mid v]=v_u^2/(\pi^2-c_u^2)\).
Use \(f_R^\pm=v_R-f_\theta^\pm c_R\) in AHL2.
Both (13) and (14) are local formulae for the same measures.
There is no need to continue a chosen lift across changes in
the number of components.

**Strict motion on every time interval.** If \(F\) is a balanced
planar global maximizer at \(r\) outside the tripod orbit, the
integral of (14) against \(W_i\), summed over the two-ended
charts of all labels, is positive on every nonempty open
subinterval of \((0,T)\). Thus the corresponding part of (2)
is strictly positive before any use of (7) or (8).

To prove this, the input centroids are nonzero by the full rank
result used below. Thus each \(\nabla f_i(t,0)\) is nonzero
except at isolated times. It is analytic in \(e^{-t}\), with
linear coefficient at zero the input centroid by differentiating
the Mehler kernel. Choose a compact time interval of positive
length avoiding those times in the given open interval. On
sufficiently small circles the scores after subtracting their
values at zero and dividing by \(R\) are uniformly close in
angular \(C^2\) to their nonzero linear parts. Each then has
exactly two critical points, both nondegenerate. All interior
ranks are regular and have two ends. Moreover \(W_i>0\) there
by the endpoint difference in AHL3, since a nonzero centroid
forces a positive measure of radii with \(0<p_i<1\). If the
integral vanished, at a common time the three centres would
each be constant on an open rectangle of radii and ranks by
(14) and smoothness. The next argument rules this out.

### Rigidity from individual reflection axes

Let \(F\) be a balanced planar maximizer at \(0<r<1\). Suppose
each \(F_i\) is invariant almost everywhere under a reflection
\(S_i\) in a line through zero, possibly different for each label.
Then \(F\) is a regular tripod.

This applies if, at one positive time, each \(f_i(t)=H_tF_i\)
has upper sets on a nonempty open rectangle of radii and regular
ranks that are single arcs with centre independent of both variables.
Indeed the two endpoints have equal scores and are mirror images
across one fixed line. Varying radius and rank sweeps out an open
set of endpoints since each endpoint angle moves at speed \(\pi\)
in rank. Real analyticity extends the equality over the plane.
Reflection commutes with \(H_t\), which is injective by its positive
Hermite multipliers. Thus each input has the required symmetry.

The [Gaussian moments](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
\(m_i=\int x F_i(x)\,d\gamma_2(x)\) span the plane and sum to zero.
Hence each pair is independent, \(S_i\) fixes the line through
\(m_i\), and the three rays along \(m_i\) have successive gaps
\(\beta_{ij}\in(0,\pi)\) in radians. Denote the open sector between
rays \(i,j\) of angle \(\beta_{ij}\) by \(C_{ij}\).

Use [adjusted winning scores](THREE_CELL_WEIGHTED_ANGULAR_PRICES.md#wap3-a-quadratic-allowance-at-a-maximizer)
\(V_i=P_rF_i-b_i^*\). In the half-plane \(H\) of \(S_i\) containing
\(m_j\), only labels \(j,k\) can be exchanged by reflection.
By [DG12](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#exact-comparisons-within-reflection-orbits)
all mismatched pairs have the same orientation almost everywhere.
In fact \(F_j(x)-F_j(S_ix)\ge0\) there with strict inequality on a
set of positive measure, since its integral against the inward
normal coordinate over \(H\) equals that coordinate of \(m_j\).
The strictly positive odd Mehler kernel on \(H\times H\) gives
\(V_j(x)>V_j(S_ix)\) everywhere in \(H\), while \(V_i\) is even.

Thus on every circle of positive radius each pair contrast is
nonconstant and analytic, with only finitely many zeros. Taking
score winners gives continuous fractions in radius by dominated
convergence. For almost every radius these winners have the three
individual symmetries modulo angular null sets. Fix such a circle,
ignoring isolated ties. At a jump between \(i,j\) the reflected point
under \(S_i\) still has \(i\) among its winners by taking limits
from the \(i\) side. Hence the jump is in \(\overline H\) by strict
score ordering. Applying the same argument with \(i,j\) exchanged
places the jump in \(\overline C_{ij}\). A jump there on either
bounding ray is impossible by evenness of the corresponding label.

The distances of the jumps in \(C_{ij}\) from ray \(i\) are
therefore the same set \(D_i\) as for \(C_{ik}\), by reflection.
Indeed the reflection preserves a jump of the indicator of \(i\),
and no such jump can lie in \(C_{jk}\).
All three sectors have the same number \(n\) of jumps. If positive,
each \(C_{ij}\) uses only \(i,j\), starting with \(i\) and ending
with \(j\) by continuity of the labelling across each bounding ray.
Thus \(n\) is odd. Since \(D_j=\beta_{ij}-D_i\), going around the
three sectors gives \(D_i=2a_i-D_i\), where \(a_i=\pi-\beta_{jk}\).
In increasing order \(d_1,\ldots,d_n\) the total length of \(i\)
in \(C_{ij}\) is \(d_1-d_2+\cdots+d_n=a_i\) by this symmetry.
It follows that \(p_i=a_i/\pi\) on every such nonconstant circle.

The fractions thus lie almost everywhere in a fixed finite set
including the three pure vectors. Continuity forces a constant
profile, and balance makes it equal thirds. The
[equality case of (G7)](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments)
now gives the tripod.

## MC5. The sharp translation coefficient from the moving centres

In MC5 and its limiting formulae below, \(a_i\) denotes an angle displacement, \(m_i\) the
input moment, and \(J\) the kernel difference below.
Fix \(0<r<1\), put \(T=T_r\), \(b=\mathbf1/3\), and use
\[
 J(R,S)=K_r(R,S,1)-K_r(R,S,-1/2),\qquad
 d\kappa(R)=d\mu(R)\int J(R,S)d\mu(S).
\]
For feasible widths \(p^\epsilon\) with
\((p^\epsilon-b)/\epsilon\to h\) strongly in \(L^2(\kappa)\),
\[
 \lim_{\epsilon\downarrow0}\epsilon^{-2}\inf_{F:p^\epsilon} L_r(F)
   =\frac1{12}\iint J(R,S)|h(R)-h(S)|^2\,d\mu(R)d\mu(S).
\]
The lower bound holds for every sequence of ordinary realizations.
It recovers the full coefficient needed in the
[translation obstruction](THREE_CELL_ANGULAR_TRANSLATION_OBSTRUCTION.md).
The measure \(\kappa\) has density comparable to \(R^2\) near zero by
the exponential kernel formula, so inverse-radius directions are allowed.

Here is a finite estimate on every compact patch \(P\) of
\(0<t<T,\ R>0,\ 0<u<1\). Set \(z=p-b\),
\(a_i=(\pi/3)(z_{i+2}-z_{i+1})\) in cyclic order, and
\[
 dw(S)=S e^{-rS^2/(2(1-r))}d\mu(S),\qquad
 E=L_r(F)+\int|z|^2dw.
\]
Let \(I=1_{\{|\theta|<\pi/3\}}\), \(Y_t=-\partial_\theta H_t I\).
Thus \(Y_0=\delta_{\pi/3}-\delta_{-\pi/3}\) in radians, with a factor
\(1/(2\pi)\) when integrated against angular probability. For \(t>0\),
\(Y_t=H_tY_0>0\) on \(0<\theta<\pi\) by the endpoint kernel difference.
Define \(q_a=H_t(aY_0)/Y_t\) and use the physical gradient
\(|\nabla q|^2=q_R^2+R^{-2}q_\theta^2\). For sufficiently small \(E\),
\[
 \sum_i\int_P(W_{r,i}+Z_{r,i})dB_i
 \ge 2\int_P Y_tY_{2T-t}\sum_i|\nabla q_{a_i}|^2\,dt\,d\mu\,du
             -O_{P,r}(E^{3/2}),\qquad \theta=\pi u .
\]
This estimates one integral on the patch, without subdividing the radii.

**Locating the three interfaces to first order.** Write \(m_i\)
for the first angular moment vector of label \(i\), \(A(x)=\sin(\pi x)/\pi\).
The [first-mode bound GAC2](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac1-the-first-mode-comparison-before-pairwise-relaxation)
and \(2RS\le R^2+S^2\) bound \(L_r\) below by \(r/(1-r^2)^2\) times
\(\sum_i[(\int A(p_i)dw)^2-|\int m_i\,dw|^2]\).
The first integrals stay bounded below as \(E\to0\). For each \(i\)
take the third-arc \(I_i\) centred on the direction of \(\int m_i\,dw\).
Its integrated cosine regret against \(F_i\), subtracting the endpoint
value \(1/2\) from cosine, is \(O_r(E)\). Indeed the width correction
\(A(1/3)-A(p_i)+(p_i-1/3)/2\) is \(O(|z_i|^2)\).
This regret dominates a constant times
\(\int\!\int\mathrm{dist}(\theta,\partial I_i)|F_i-I_i|d\theta\,dw\),
hence also \(\int(\int|F_i-I_i|d\theta)^2dw\) by filling nearest the ends.
Any overlap of two third-arcs costs at least its length in total mismatch
on every circle. Thus the cyclic centre spacings are at least
\(2\pi/3-O_r(\sqrt E)\), hence within \(O_r(\sqrt E)\) of \(2\pi/3\).
Move the centres to one regular tripod, reflecting if necessary to
arrange cyclic order. Both estimates persist by the mismatch bound
and the quadratic distance cost of moving an endpoint.

Measure angles from each new bisector. Let \(\Delta_{i,\pm}\)
be the integrals of \(F_i-I_i\) in radians on the positive and negative
semicircles, and \(d_i=(\Delta_{i,+}-\Delta_{i,-})/2\).
Then \(\sum_\pm\Delta_{i,\pm}=2\pi z_i\) and
\(\int|\Delta_{i,+}+\Delta_{i+1,-}|dw=O_r(E)\).
Indeed on a fixed small neighbourhood of their shared end the sum
of the two errors equals minus the third label, far from its ends.
Every remaining term is away from its own ends. Consequently
\(d_i=\omega+a_i+O_{L^1(w)}(E)\) with \(\omega=\sum d_i/3\),
since \(a_i-a_{i+1}=\pi z_{i+2}\). The \(d_i\) are \(O(\sqrt E)\)
in \(L^2(w)\), giving weak compactness after this normalization.

**Smoothing and reading the phase.** On the time and radial projection
of \(P\), for all angles, \(f_i-H_t I=O_{C^2}(\sqrt E)\).
Indeed receiving derivatives of the kernel through order two are
bounded by a polynomial times \(\exp[-\lambda S^2+O(S)]\),
\(\lambda=e^{-2t}/(2(1-e^{-2t}))\).
Cauchy–Schwarz against \(w\) works even up to time \(2T\), since
\(2\lambda+1/2-r/(2(1-r))\ge1/(2(1+r))\) and
\(\int_0^1 d\mu(S)/S<\infty\).
For the odd part in receiving angle the kernel and its source angular
derivative, including first receiving derivatives, are instead bounded by
\(C_{P,r}\,dw/d\mu\) because reflection cancels the constant term at \(S=0\),
and \(t<T\) gives \(\lambda>r/(2(1-r))\) uniformly on the patch.
Thus replacing the two semicircle errors by point masses at their
respective ends costs \(O_{C^1}(E)\) in the odd part by the distance
estimate. This part is \(H_t((\omega+a_i)Y_0)+O_{C^1}(E)\).

All selected superlevels now have just two regular ends by strict
monotonicity of \(H_t I\) on the open semicircle and smooth convergence.
Equating the scores at \(c_i\pm\pi u\) gives
\(c_i=q_{\omega+a_i}+O_{C^1}(E)\) since the unperturbed derivative of the
difference is \(-2Y_t\), bounded away from zero, and the perturbation
at zero centre is twice its odd part. Taylor expansion and one implicit
differentiation give the stated error by the \(C^2\) estimate.
Also \(-v_{i,u}=\pi Y_t+O(\sqrt E)\), and both weights equal
\(\pi Y_{2T-t}+O(\sqrt E)\). For \(W\) use the kernel bound above
on the centred arc changes. For \(Z\) also use
\(\|v(T)-H_T C(p)\|_2^2\le L_r\) from AHL1 (3) and positive remaining
smoothing time. Substitute in the single-arc density formula and use
\(\sum_i q_{a_i}=0\) to drop the common phase square. This proves
the patch estimate.

**Exhaustion.** For bounded radial \(a\), set \(X=H_t(aY_0)\),
\(Y=Y_t,\ Z=Y_{2T-t}\). Then
\[
 2\int_0^T\!\int YZ|\nabla q_a|^2\,d\mu\,du\,dt
 =\langle a^2Y_0,H_{2T}Y_0\rangle-\|H_T(aY_0)\|_2^2
 =\frac1{4\pi^2}\iint J(R,S)(a(R)-a(S))^2d\mu(R)d\mu(S).
\]
Indeed \(q_a=X/Y\) is even and bounded by \(\|a\|_\infty\) by odd
reflection. It extends smoothly through the horizontal axis since
\(Y/x_2\) is strictly positive there by the difference of the two ray
kernels. For the planar OU generator \(D\),
\((\partial_t-D)(Yq_a^2)=-2Y|\nabla q_a|^2\).
Pair with the backward solution \(Z\) and integrate. Spatial cutoffs
at infinity are justified away from time zero by bounded \(q_a\)
and polynomial growth of the smoothed rays and their derivatives
(by Gaussian integration on each ray). At time zero Jensen on the
upper semicircle gives \(X^2/Y\le H_t(a^2Y_0)\).
The matching lower limit of \(\int YZq_a^2\) follows from
\(q_a^2\ge2q_a g-g^2\) for smooth compactly supported radial \(g\).
Move \(H_t\) onto the smooth test functions and then approximate
\(a\) in \(L^2(\kappa)\). The last equality pairs the two signed rays.
The identity extends by truncation to \(L^2(\kappa)\) since it controls
the gradient norm of differences and the smoothed ratios converge
locally with derivatives. Here \(dw\lesssim_r d\kappa\) by restricting
the partner radius in \(J\) to \([1,2]\).

For the lower limit it suffices to take \(L_r=O(\epsilon^2)\).
Divide the patch estimate by \(\epsilon^2\), pass to the limit and
exhaust the open domain using AHL1 (3). The identity and
\(\sum_i(a_i(R)-a_i(S))^2=(\pi^2/3)|z(R)-z(S)|^2\)
give the coefficient claimed. For the upper limit use consecutive arcs
with centres shifted by \(a_i\) from the tripod. For one label let
\(I(\delta)\) be the kernel pairing of the two arcs at relative
displacement \(\delta\) in radians. It is even and differentiating the
two pairs of endpoints gives
\[
 |I''|\le [K_r(R,S,1)-K_r(R,S,-1)]/(2\pi^2)\le 2J/(3\pi^2),
 \qquad -I''(0)=J/(2\pi^2)\ \text{at thirds}.
\]
The bound uses \(1-e^{-2x}\le(4/3)(1-e^{-3x/2})\).
Taylor's formula at zero with \(\delta=a_i(R)-a_i(S)\) therefore
gives the matching limit by strong \(L^2(\kappa)\) convergence
(the squared scaled differences converge in \(L^1(J\,d\mu\,d\mu)\)).
This argument is at fixed correlation. It gives no uniform control
of the patch error as the correlation tends to one.

## MC6. One loss curve, including mass that escapes in the limit

Here is a consequence for a single genuine configuration tested at
**all** rates in a compact interval \(K\subset(1/3,1)\). This can be
the entire closed band between the two known unrestricted results.
Write \(w(R)=\min(R,1)\), \(z=p-\mathbf1/3\), and put
\[
  e_r^2=L_r(F)+R_r(C),\qquad
 R_r(C)=-2\langle C-C(\mathbf1/3), P_r C(\mathbf1/3)\rangle .
\]
Here \(R_r(C)\) is the linear score loss of the centred arcs
from the three centred reference arcs, and is nonnegative.
There are \(c_K,C_K,\delta_K>0\) such that every balanced planar
colouring with \(\int w|z|^2d\mu\le\delta_K\) satisfies
\[
             c_K e_r^2\le L_s-X_s\le C_K e_r^2
                      \qquad(r,s\in K).                       \tag{15}
\]
Under this width hypothesis, a small deficit at one rate controls
the angular cost at every other rate by (15) with the two rates
interchanged and \(L_r\le e_r^2\). There is also a
sharp conclusion. Under the strong convergence hypothesis of MC5,
any configurations attaining the minimum angular loss to
\(o(\epsilon^2)\) at **one** rate in \(K\) do so at all rates of
\(K\), uniformly. The constants in (15) are existential.

We prove a common limiting formula. It retains a nonnegative term
for angular errors concentrated on exceptional radii. Compare the
[width neighbourhood from sharp caps](THREE_CELL_SHARP_CAP_COMPATIBILITY.md#uniform-radial-width-neighborhood-for-actual-partitions),
which gives a local reserve in a norm of the widths.

### Compactifying the linear score loss

Use a regular tripod \(I\) and angle \(\varphi\in[0,\pi]\) from
the bisector of the cell under consideration. Set \(\alpha=\pi/3\),
\(V_s=P_s I_i\) in these coordinates,
\(G_s(R,\varphi)=|V_s(R,\varphi)-V_s(R,\alpha)|\), and
\(y_s(R)=-\partial_\varphi V_s(R,\alpha)\).
Fix \(s_0\in K\). The functions \(G_s/G_{s_0}\) extend to strictly
positive continuous functions \(\rho_s\), jointly in \(s\) and the
following compact space.
\[
 {\cal X}=\overline{\{(R,\varphi,R(\varphi-\alpha)):
                       R>0,\ 0\le\varphi\le\pi\}}
 \ \subset [0,\infty]\times[0,\pi]\times[-\infty,\infty].
\]
Also \(G_s\ge c w|\varphi-\alpha|\) uniformly for \(s\in K\).
At finite positive radius use strict monotonicity on the open
semicircle by the kernel endpoint difference. At the interface
\(\rho_s=y_s/y_{s_0}\). At zero the linear Taylor term of the score
is a positive constant times \(l_s R\cos\varphi\), with
\(l_s=s/\sqrt{1-s^2}\), and the remainder is \(O_K(R^2)\) also
in angular derivative. The limiting ratio is \(l_s/l_{s_0}\).
At infinity with bounded \(x=R(\varphi-\alpha)\) the score tends
to \(\Phi(-l_s x)\), with convergence of the derivative in \(x\),
where \(\Phi\) is the standard normal distribution function.
Indeed the near side has signed distance
\(-l_sR\sin(\varphi-\alpha)\) in noise units, and the other
half-plane fails with exponentially small probability. Its error
in the derivative is also exponentially small by differentiating
the shifted Gaussian density and using Cauchy–Schwarz. This gives
the ratio of the absolute deviations from \(1/2\), continued by
\(l_s/l_{s_0}\) at \(x=0\). For unbounded \(|x|\) tending to
infinity the ratio tends to one by the same half-plane bounds,
since on the inside both margins diverge and on the outside one
diverges with the wrong sign. These estimates give the asserted
lower bound and compactness.

For any fitted tripod put \(D_i=F_i-I_i\) and define
\[
 R_s(F)=2\sum_i\int G_s |D_i|\,d\mu\,d\sigma,\qquad
 L_s-X_s=R_s(F)-\langle D,P_sD\rangle .                        \tag{16}
\]
Indeed subtract the common endpoint score in the linear term
and use the sign of \(D_i\). Write \(n(R)=\int\sum_i|D_i|d\sigma\).
Filling nearest the two ends of each arc gives
\(\int wn^2d\mu\lesssim_K R_s(F)\).

### Controlling the global error from a single rate

Suppose \(r_j\in K\) and \(e_{r_j}\le C\epsilon_j\) with
\(\epsilon_j\downarrow0\). Suppress \(j\) in the estimates below.
Use the MC5 cosine fit at \(r_j\). With
\(dw_j=b_{r_j}(R)d\mu\) using **MC1's radial weight**, we have
\(\int n^2dw_j=O(\epsilon^2)\) and integrated endpoint distance
error \(O(\epsilon^2)\) in that measure. The fit is uniform since
the rates stay in \(K\) and \(dw_j\lesssim_K w\,d\mu\).
After fitting, rotate by a further \(O(\epsilon)\) so that
\(\sum_i\int\sin\theta\,D_i\,d\sigma\,d\mu=0\) on \(1<R<2\),
using angles from the respective bisectors. Indeed the summed
complex first moment there is within \(O(\epsilon)\) of a positive
constant. The estimates on the fit persist.

Uniformly on \(K\) the kernels
\[
                 \frac{K_s(R,S,1)}{\sqrt{w(R)w(S)}}
\]
have a common square-integrable majorant in \(\mu\otimes\mu\).
Use \(K_s(R,S,1)\le C_K\exp[s(R^2+S^2)/(2(1+s))]\)
and \(\int_0^1 d\mu/w<\infty\). Thus
\(\langle D,P_sD\rangle\le C_B\epsilon^2+
o_{B\to\infty}(1)\int wn^2d\mu\) by using the fit on \(R,S\le B\)
and the kernel tail elsewhere. For centred arcs the same expansion as (16)
gives
\[
 -X_s=R_s(C)-\langle C-C(\mathbf1/3),P_s(C-C(\mathbf1/3))\rangle .
\]
Here \(R_s(C)=2\sum_i\int G_s |C_i-C_i(\mathbf1/3)|d\mu\,d\sigma\)
with the centred reference. In particular
\(R_s(C)\gtrsim_K\int w|z|^2d\mu\) as used in the fit, and
\(R_s(C)\lesssim_K\int R|z|^2d\mu\) by the spatial gradient bound.
The quadratic form is nonnegative, so \(L_{r_j}-X_{r_j}\le e_{r_j}^2\).
In (16) at \(r_j\) absorb the small tail into \(R_{r_j}(F)\).
Comparability of all the \(G_s\) now gives
\[
           \sup_{s\in K} R_s(F)+\int wn^2d\mu=O_K(\epsilon^2). \tag{17}
\]

### The common curve

Take a subsequence so that \(z/\epsilon\) and
\(\Delta_{i,\pm}/\epsilon\) of MC5 converge weakly in
\(L^2(w\,d\mu)\) to \(h\) and \(\ell_{i,\pm}\), respectively.
The adjacent cancellation in MC5 holds on every compact annulus
and gives
\[
 \ell_{i,\pm}=\pi h_i\pm(\omega+a_i),\qquad
 a_i=\tfrac\pi3(h_{i+2}-h_{i+1}),\qquad \int_1^2\omega\,d\mu=0.
\]
The gauge follows by replacing sine on the two semicircles by
its values at the ends, with \(O(\epsilon^2)\) integrated error.
Balance passes to \(h\) since \(1/w\) is integrable.

Pass also to a weak limit \(\Lambda\) of the nonnegative measures
\(2\epsilon^{-2}\sum_i G_{s_0}|D_i|d\mu\,d\sigma\) on \({\cal X}\),
using for each label its own angle from the bisector. On the
interface \(\varphi=\alpha,\ x=0\) this limit dominates
\[
 d\Lambda_0(R)=\frac{y_{s_0}(R)}{2\pi}
                       \sum_{i,\pm}\ell_{i,\pm}^2\,d\mu(R).
\]
Indeed test by a continuous nonnegative function on a compact
annulus. In an angular strip of half-width \(\eta\) around each
endpoint, replace its product with \(G_{s_0}\) from below by
the nonnegative part of the interface coefficient
(test value times \(y_{s_0}\)) less a uniform \(o_{\eta\to0}(1)\),
times distance. For a signed mass \(m\) in radians in that strip,
filling on the appropriate side costs at least \(m^2/2\) in
distance. The discarded part of each semicircle has signed mass
\(O_\eta(\epsilon^2)\) in radial \(L^1\) by (17), and after
division by \(\epsilon\) stays bounded in \(L^2\), so its weak
limit is zero. Apply weak lower semicontinuity, shrink the strip
and exhaust the annuli. Put \(\Xi=\Lambda-\Lambda_0\ge0\).
Since \(y_s(R)=\int \mathcal J_s(R,S)d\mu(S)/(2\pi)\), where \(\mathcal J_s\) here
is the difference of kernel values in MC5, finiteness gives
\(h,\omega\in L^2(R\,d\mu)\). The row is comparable to \(R\)
uniformly on \(K\) by the formula for \(D(t)\) before
[LO3](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions).

For the quadratic form in (16), replace \(D_i/\epsilon\) on
each semicircle by a point mass at its endpoint, with mass
\(\Delta_{i,\pm}/(2\pi\epsilon)\) in angular probability.
On compact annuli this gives \(o(1)\) error in the pairing by
the kernel derivative bound, the \(O(\epsilon^2)\) integrated
distance error and the \(O(\epsilon)\) total mismatch.
The omitted annuli are uniformly harmless by (17) and the
square-integrable majorant. The resulting radial integral
operators are compact, with kernels continuous in \(s\) in
Hilbert–Schmidt norm after the weight adjustment. Thus weak
convergence suffices, uniformly on \(K\). The linear term also
converges uniformly after division by \(\epsilon^2\) by joint
continuity of \(\rho_s\).

Consequently, uniformly in \(s\in K\),
\[
 \boxed{\quad
 \frac{L_s-X_s}{\epsilon^2}\ \longrightarrow\
 {\cal C}_s(h)-{\cal H}_s(h)
 +\frac{3}{4\pi^2}\iint \mathcal J_s(R,S)(\omega(R)-\omega(S))^2d\mu^2
 +\int_{\cal X} \rho_s\,d\Xi .\quad}                             \tag{18}
\]
Here \({\cal C}_s\) is the compatible cost on the right of MC5's
limit and \({\cal H}_s\) the aligned quadratic gain
[EA1](THREE_CELL_EXACT_ALIGNED_HESSIAN.md#exact-quadratic-coefficient),
summed over labels. To verify the factors, the even endpoint masses
are \(h_i/2\) at both ends and the odd ones are
\(\pm(\omega+a_i)/(2\pi)\). Their interaction vanishes by reflection.
Subtract the even pairing from the even part of \(\int \rho_s d\Lambda_0\)
to get \(-{\cal H}_s\). Each odd part gives \(1/(4\pi^2)\) times
the squared-difference integral for \(\omega+a_i\) as in MC5.
Since \(\sum a_i=0\), this gives the first and third terms of (18).
In particular no new error measure can be chosen for a new rate.

For balanced widths, [LO4](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md#an-analytic-comparison-for-all-consecutive-arc-directions)
with \(x=R/\sqrt2\) gives
\[
 {\cal C}_s(h)-{\cal H}_s(h)\ \ge\
 \sqrt{\pi/2}\,(s-1/3)\sqrt{(1-s)/(1+s)}
                         \int R|h|^2d\mu .                    \tag{19}
\]
This holds also for the inverse-radius direction. If (18) vanishes
anywhere on \(K\), then \(h=0,\ \Xi=0\), and \(\omega\) is constant
by strict positivity of \(\mathcal J_s\). The gauge makes it zero, so
\(\Lambda=0\) and \(R_{r_j}(F)=o(\epsilon^2)\).
This forces \(e_{r_j}^2=o(\epsilon^2)\). Indeed the centred
quadratic form above is at most \(C_K\int w|z|^2d\mu\) by the
kernel majorant, and \(|z|\le n\).

### Consequences

If \(e_{r_j}\to0\) through positive values, choose
\(\epsilon_j=e_{r_j}\). Every subsequence has a further subsequence
with the continuous limit (18), strictly positive everywhere and
bounded on \(K\). This proves both estimates of (15) for small
\(e_r\), with uniform constants by contradiction. If only
\(\int w|z|^2d\mu\to0\), then the centred changes tend to zero in
\(L^1\), hence \(X_s\) and \(R_s(C)\) tend uniformly to zero.
When \(e_{r_j}\) stays bounded below the upper bound is immediate.
A failure of the lower bound along such a sequence would force
\(L_{s_j}\to0\) at some \(s_j\in K\) since \(L\ge0\). The cosine
fit at \(s_j\) would then give convergence in Gaussian disagreement
to a tripod after rotation and possible reflection, by restricting
first to compact annuli. This contradicts the lower bound on
\(e_{r_j}\). If \(e_r=0\), the rank-one term and equal widths force
a tripod directly. This proves (15).

Finally under MC5's strong hypothesis, \(R_s(C)=O(\epsilon^2)\)
and \(X_s/\epsilon^2\to{\cal H}_s(h)\) uniformly on \(K\).
For the latter statement use the endpoint derivatives in EA1 and
subtract the constant-in-angle kernel \(K_s(R,S,-1)\) in the
Taylor estimate. Its mixed contribution must be kept, but the
remaining second derivatives are bounded by a constant times
\(\mathcal J_s(R,S)\), as in MC5. The constant kernel's pairing converges
by the square-integrable majorant and strong convergence on compact
annuli, with uniformly small tails since the scaled widths are
bounded in \(L^2(w\,d\mu)\). In the remainder the squared scaled
widths are uniformly integrable against \(R\,d\mu\). The rows of
\(\mathcal J_s\) are uniformly bounded by \(C_K R\), so truncating to compact
annuli and using Taylor convergence there suffices. For cross tails
with only one variable truncated, first confine the variable carrying
the square to a compact annulus and then enlarge the other annulus
using the Gaussian kernel bound. The same argument gives the uniform
MC5 upper bound for consecutive arcs.

If the loss is minimal to \(o(\epsilon^2)\) at a single rate,
(18) now forces both the common rotation term and \(\Xi\) to
vanish. It follows by subsequences that
\(L_s/\epsilon^2\to{\cal C}_s(h)\) uniformly on \(K\).
The infima themselves converge to the same curve after scaling.
Otherwise choose an offending rate sequence and near-minimizers
there. The consecutive upper bound gives \(e_{r_j}=O(\epsilon_j)\)
and (18) contradicts a shortfall bounded away from zero.
This last comparison of costs also works without balance by
omitting (19).

**Remaining gap.** The limiting formula controls all rates at once
but requires a small angular or width error to obtain (15).
At finite distance, (10)–(11) and (14) are still available.
There is no proof here that their combined cost beats every
positive aligned gain at a putative worst ratio.
