# An optimized sign comparison for interface translations

Let \(0<\rho<1\). Orient the three possible interfaces
cyclically and put \(D_e=e_i-e_j\) on edge \(e=(i,j)\).
Then \(D_e\cdot D_f=-1\) for distinct tags. For a unit
direction \(v\) define
\[
 X_{ef}(v)=\iint_{\Sigma_e\times\Sigma_f}
 M_\rho(x,y)|N_e(x)\cdot v||N_f(y)\cdot v|
                      \,d\nu_e(x)d\nu_f(y),
 \qquad
 \mathcal R_\rho(A)=4\mathbb E_v\left[
    \sum_e X_{ee}+\sum_{e<f}X_{ef}-2\min_{e<f}X_{ef}\right],
\]
where \(d\nu_e\) is Gaussian surface measure and the
expectation over \(v\) is uniform on the planar unit circle.
An absent tag has zero interaction.

For every actual balanced maximizer,
\[
                         \mathcal R_\rho(A)\le S_\rho'(A).
                                                               \tag{AS1}
\]
Indeed use (AR1) on speeds \(\epsilon_e|N_e\cdot v|\) with
constant signs \(\epsilon_e\in\{-1,1\}\) per tag. The
positive within-tag terms are unchanged, and the optimum
makes two positive cross terms and leaves a negative
term at the smallest \(X_{ef}\). Thus
\(\rho[2\sum X_{ee}+2(\sum X_{ef}-2\min X_{ef})]\) is
bounded above by \(\sum_e\int a_e (N_e\cdot v)^2\,d\nu_e\).
Average \(v\) and use \(\sum_e\int a_e\,d\nu_e=\rho S_\rho'(A)\),
which follows from (AR1) on the two coordinate translations
and the Gaussian derivative identity. The interface form
domain and finiteness are those of (AR1).

The regular tripod has equality in (AS1) in every
direction before averaging. Its three cyclic normals sum
to zero, so the largest absolute projection equals the
sum of the other two. All three cross interactions
have the same scalar coefficient multiplying the absolute
projected normals. The translation sign choice therefore
leaves its single negative cross term at the smallest
product \(X_{ef}\).

With \(p_e=N_e\cdot v\), (AR1) on translations also writes
the same restriction without \(a_e\):
\[
 \sum_e\iint M_\rho(|p_ep_e'|-p_ep_e')
 +\sum_{e<f}\iint M_\rho(|p_ep_f'|+p_ep_f')
                        \le 2\min_{e<f}X_{ef}.               \tag{AS2}
\]
Every integral here uses its indicated pair of surface
measures. In particular same-tag reversals in a
direction can cost at most twice the weakest cross
interaction. At a right contact, (AS1) gives
\(\mathcal R_\rho(A)\le \mathcal R_\rho(T)\).
An unconditional geometric lower comparison for this
functional would therefore suffice to exclude that
contact. The next calculation shows why the proposed
lower comparison needs extra restrictions.

## The optimized interface functional can improve on the tripod

At \(\rho=393/500\) there are smooth balanced radial twists
of the tripod with
\[
                         \mathcal R_\rho(A_\epsilon)
                              <\mathcal R_\rho(T).           \tag{AS3}
\]
This is a counterexample to its minimization over
arbitrary balanced partitions.

Twist all three rays by \(\epsilon f(t)\) at physical radius
\(t\), with \(f(t)=e^{-t^2}\). All circular widths remain
\(1/3\), so every \(A_\epsilon\) is an ordinary balanced
partition. Let \(P_e^\epsilon(t)\) be the cyclic normal
times the ray length factor with respect to \(dt\).
In the frame rotated by the local twist, that vector
is the original normal minus \(\epsilon t f'(t)\)
times the original tangent. For every \(v\), put
\(p_e^\epsilon(t)=P_e^\epsilon(t)\cdot v\),
\(p_e^0=N_e^0\cdot v\), and \(g_e=|p_e^0|\).
We have \(p_e^\epsilon(t)=p_e^0+O(|\epsilon|)\) uniformly
in \(t,v,e\). In the \(dt\,ds\) representation,
write \(K_{ef}^\epsilon(t,s)\) for the planar joint
Gaussian density at the two twisted endpoints.
The absolute normal integrations then use exactly
\(|p_e^\epsilon p_f^\epsilon|\) against this kernel.
Uniformly in \((t,s)\), \(K_{ef}^\epsilon-K_{ef}^0\)
is bounded by \(O(|\epsilon|)(1+ts)e^{-c(t^2+s^2)}\)
for some \(c>0\). This follows by the mean value
formula in the angular displacement and the upper
exponential \(e^{-(t^2+s^2)/(2(1+\rho))}\).
For distinct tags there is one common baseline
kernel \(K_\times^0\) because all pair ray angles
have cosine \(-1/2\).

These estimates imply
\[
     \mathcal R_\rho(A_\epsilon)-S_\rho'(A_\epsilon)
                                      =O(|\epsilon|^3).      \tag{AS4}
\]
To see this, fix \(v\) and order \(g_1\le g_2\le g_3\),
relabeling tags for this comparison only.
Then \(g_3=g_1+g_2\) and \(g_2\ge1/2\).
The latter follows from \(\sum g_e^2=3/2\) and
\(g_3\le1\). Put \(Q_1=\iint
K_\times^0(t,s)|p_1^\epsilon(t)|\,dt\,ds\)
and \(q_\times=\iint K_\times^0>0\).
For \(j=2,3\) the shared baseline kernel gives
\[
 X_{1j}=g_jQ_1+O(|\epsilon|(g_1+|\epsilon|)),
       \qquad Q_1=q_\times g_1+O(|\epsilon|).
\]
Thus \(X_{13}-X_{12}=q_\times g_1^2+
O(|\epsilon|(g_1+|\epsilon|))\). Moreover
\(X_{23}-X_{12}=q_\times g_2^2+O(|\epsilon|)>0\)
for sufficiently small \(\epsilon\). If \(g_1\)
exceeds a sufficiently large constant times
\(|\epsilon|\), each projection has its original
sign along the ray and the optimum sign choice
still sacrifices the pair \(12\). The signed
translation and optimized absolute expressions
then agree exactly at \(v\).

It remains to consider \(\{g_1\le C|\epsilon|\}\),
of angular measure \(O(|\epsilon|)\).
Here \(p_1^\epsilon=O(|\epsilon|)\) uniformly,
and the two other projections retain opposite
signs. Their signed interaction already equals
the optimal positive contribution. The two
signed cross interactions involving the first
tag sum to \(O(|\epsilon|^2)\): replace the other
projections and both cross kernels by their
baseline values, using \(p_2^0+p_3^0=-p_1^0\).
The optimized cross contribution involving the
first tag equals \(|X_{12}-X_{13}|=O(|\epsilon|^2)\).
The same-tag discrepancy for the first tag
is \(O(|\epsilon|^2)\); the other tags have none.
The signed expression averaged over \(v\) equals
\(S_\rho'(A_\epsilon)\), by integrating the
Gaussian heat identity by parts on both endpoint
coordinates and averaging the two projected
normals. Equivalently differentiate the Gaussian
pair density and use the smooth interfaces.
Together with the angular measure bound this proves
(AS4).

For the coefficient of \(\epsilon^2\) in
\(S_\rho(T)-S_\rho(A_\epsilon)\), put \(d=1-\rho^2\),
\(c=\rho ts/d\) and \(d\mu(t)=t e^{-t^2/2}\,dt\).
The circular Fourier weights for a sector are
\(\sin^2(m\pi/3)/(\pi m)^2\) in nonzero
degree \(m\). Summing \(m^2\) times the weights of
the three sectors against the angular kernel gives
\(3(e^c-e^{-c/2})/(2\pi^2)\). Thus the coefficient is
\[
 \mathcal D_f(\rho)=\frac{3}{4\pi^2}
  \iint \frac{e^{-\rho^2(t^2+s^2)/(2d)}}{d}
       (e^{c}-e^{-c/2})(f(t)-f(s))^2\,d\mu(t)d\mu(s).
\]
In particular
\(S_\rho'(A_\epsilon)=S_\rho'(T)-
\epsilon^2\mathcal D_f'(\rho)+O(\epsilon^4)\).
The Taylor remainder remains \(O(\epsilon^4)\)
after differentiating in any compact correlation
neighborhood of \(393/500\). One bound sums the
higher Fourier weights against \(I_m(c)\):
all needed moments are bounded by a polynomial
in \(c\) times \(e^c\), by differentiating
\(e^{c\cos\theta}\). After the radial Gaussian
factor they have integrable Gaussian decay with
polynomial factors in \(t,s\).

The attached directed scalar replay gives
\(\mathcal D_f'(393/500)>12/1000\). In fact
\((f(t)-f(s))^2=e^{-2t^2}+e^{-2s^2}
-2e^{-t^2-s^2}\), so all terms reduce to the
quadrant integral
\[
 \int_0^\infty\!\int_0^\infty ts e^{-a t^2-b s^2+c ts}\,dt\,ds
 =\frac{1}{4ab}\left[
    \frac1{1-q^2}+
    \frac{q(\pi/2+\arcsin q)}{(1-q^2)^{3/2}}\right],
 \qquad q=\frac{c}{2\sqrt{ab}} .
\]
This formula follows by differentiating the
centered bivariate Gaussian quadrant integral
after rescaling the two coordinates. Differentiate
the explicit expression in \(\rho\) and enclose it
in Arb. Equations (AS4) and the strict derivative
give (AS3) for all sufficiently small nonzero
\(\epsilon\). The twist need not be stationary,
and the example concerns the geometric comparison
rather than the maximality condition (AS1).

[Extra-coordinate interface form and translation kernel (AR1)](GAUSSIAN_MAXIMIZER_ADJACENCY_NORMAL_RANK.md)

## AS5. Concentrating the twist at the junction

The obstruction works simultaneously on **any compact interval**
\(J\subset(0,1)\), in particular the closure of the remaining PIS
gap. The examples can also have trivial orthogonal symmetry up to
relabeling, every pair of labels sharing fibers in every direction
in the sense of [EF3](THREE_CELL_EXCLUSIVE_FIBER_CLOSURE.md), and
normals spanning the plane on each pair interface.

More precisely, there are balanced ordinary partitions arbitrarily
close in Gaussian label distance to \(T\) with all these properties and
\[
  \mathcal R_\rho(A)<\mathcal R_\rho(T),\qquad S_\rho(A)<S_\rho(T)
       \quad(\rho\in J).
\]
Along a sequence of such partitions, uniformly on \(J\),
\[
 \frac{\mathcal R_\rho(T)-\mathcal R_\rho(A)}
      {S_\rho(T)-S_\rho(A)}
       \longrightarrow \frac{1}{\rho(1-\rho^2)}.                 \tag{AS5}
\]
Thus even adding a multiple of the stability deficit to the optimized
stress cannot give a geometric lower comparison at a fixed \(\rho\)
if the multiplier is below this value.

First use the common twist \(f_M(t)=e^{-Mt^2}\), \(M\ge1\).
For each fixed \(M\) the proof of (AS4) and the deficit expansion
above apply uniformly on \(J\). The normal perturbation is bounded
by a constant times \(|\epsilon|\) since \(tf'_M\) is bounded.
All kernel majorants can use the extreme rates of \(J\), and the
integral of the baseline cross kernel is bounded away from zero.
We claim convergence with one derivative in \(\rho\),
\[
   M^{3/2}\mathcal D_{f_M}(\rho)
     \longrightarrow \frac{9}{64\pi}\frac{\rho}{\sqrt{1-\rho^2}} .
                                                               \tag{AS6}
\]
Indeed in the formula for \(\mathcal D_f\), combine the radial
densities with the kernel and replace the squared difference by
\(2f_M(t)(f_M(t)-f_M(s))\) by symmetry. Substitute \(t=u/\sqrt M\).
Writing \(d=1-\rho^2,\ c=\rho us/(\sqrt M d)\), the remaining
scaled exponential difference satisfies
\[
 \sqrt M(e^c-e^{-c/2})
   =\frac{\rho us}{d}\int_{-1/2}^1 e^{vc}\,dv
   \longrightarrow \frac{3\rho us}{2d}.
\]
The integrand after this substitution and its rate derivative
are bounded by a fixed polynomial in \(u,s\) times
\(e^{-u^2-s^2/4}\), up to a constant depending on \(J\).
This follows from
\((t^2+s^2-2v\rho ts)/(2d)\ge(t^2+s^2)/4\).
The pointwise limits and their derivatives are uniform in \(\rho\)
for \(u,s>0\). The limiting integral is
\[
 \frac{9\rho}{4\pi^2d^2}
 \int_0^\infty u^2 e^{-2u^2}\,du
 \int_0^\infty s^2 e^{-s^2/(2d)}\,ds ,
\]
which gives (AS6). Both the limit and its derivative are strictly
positive on \(J\).

Now replace the three successive boundary angles by
\[
  2\pi j/3+\epsilon f_M(t)+j\epsilon^3 g(t),\qquad
  j=0,1,2,\qquad
  g(t)=t^2(e^{-t^2}-(25/9)e^{-2t^2}).
\]
The cyclic gaps stay positive for small \(\epsilon>0\) and their
integrals against \(d\mu\) remain \(2\pi/3\), since
\(\int_0^\infty t^3e^{-(a+1/2)t^2}dt=1/[2(a+1/2)^2]\).
The modification from the common twist changes stability by
\(O(\epsilon^3)\) by the two-marginal union bound. It changes
\(\mathcal R_\rho\) by \(O_J(\epsilon^3)\) too. Indeed \(g,tg'\)
are bounded, so the length-weighted normals change by this order
uniformly. The endpoint density change is bounded by the same
order times \(C_J(1+ts)e^{-(t^2+s^2)/4}\), by differentiation
in angle. Taking absolute values and the minimum over three
terms preserves this error bound after integration.

The cells are connected open sectors with varying angular endpoints,
up to null boundaries. Their limiting rays at infinity restrict any
orthogonal symmetry to a symmetry of the regular triple of rays.
The tangent rays at zero rotate this triple by \(\epsilon\), so no
common reflection survives for small positive \(\epsilon\). Unequal
gaps at a radius with \(g\ne0\) exclude both nontrivial rotations.
These tests apply also to symmetries modulo null sets by continuity
of the angular endpoints. Each arm has different limiting directions
at zero and infinity, so it lies in no line and its normals span
the plane. If two cells shared almost no fibers in some direction,
their open projections on the perpendicular axis would be disjoint
intervals by connectedness. A separating line would then contain
the entire common arm, a contradiction.

For fixed large \(M\), let \(\epsilon\downarrow0\). By (AS4) the
ratio in (AS5) tends uniformly to
\(\mathcal D'_{f_M}/\mathcal D_{f_M}\), with both differences
positive for sufficiently small \(\epsilon\). Taking \(M\to\infty\)
and choosing \(\epsilon\) sufficiently small at each step gives
(AS5) by (AS6). This argument concerns ordinary comparison shapes.
Indeed their three centered arms satisfy the stronger
[label-plane comparison LO6](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#comparison-for-three-centered-interface-arms),
which together with (LO5) excludes them at a right contact.
