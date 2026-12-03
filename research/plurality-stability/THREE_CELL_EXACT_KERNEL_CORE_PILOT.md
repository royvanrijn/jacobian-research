# Exact-kernel polar pilot and the scale of a distant-comparison margin

This pilot keeps the integrated Gaussian pair kernel and one
shared three-label assignment. Its finite surrogate allows only
constant labels on the polar panels. Two analytical comparisons
quantify the gap between its spatial resolution and a full
distant-competitor test.

[Compact-core comparison (B17)](POSITIVE_CORRELATION_CONTINUATION.md) ·
[Local score-winner rigidity](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md)

## Integrated-kernel finite assignments

Split the radial Gaussian measure into two equal annuli, and
split each angle into twelve equal intervals, with the three
reference rays among the divisions. This gives 24 panels of
equal Gaussian mass. Let \(K_{CD}=\langle1_C,T_r1_D\rangle\).
The pilot integrates these entries by using \(x=\sqrt t,y=\sqrt s\)
in the exact Gaussian radial density. The double angular
integral reduces to the integral of the angle kernel against
the triangular overlap of two equal intervals.

Assign exactly one label to each panel and exactly eight panels
to each label. Linearize the joint same-label indicators in
the objective \(\sum_{C,D}K_{CD}1_{\{\ell(C)=\ell(D)\}}\).
All pair decisions use the same label variables. The closest
simplex orientation on this grid can be taken on the angle mesh.
Indeed the overlap with a rotated reference is piecewise linear
between successive angle alignments, and the same holds after
each label permutation. Require disagreement of at least two
panels with every reference on this finite orbit, which is an
exact orbit distance threshold of \(1/12\) on this grid.

The floating-point pilot obtained the following numerical
optima, using the same balanced three-label model at both
correlations.
\[
 \begin{array}{c|c|c|c}
 r & S_r(T)&\text{best distant grid value}&
       \text{numerical gap}\\ \hline
 9/10 &0.790818245&0.769428935&0.021389309\\
 19/20&0.851419667&0.832903007&0.018516660
 \end{array}
\]
The mixed integer solver reported zero optimality gap on the
integrated numerical kernel. The aligned simplex numerical
values agreed with its exact stability within \(1.3\cdot10^{-12}\)
at both correlations. These tests are neither directed
integral enclosures nor bounds on arbitrary measurable
partitions. A positive mismatch on this grid is at least
\(1/12\), because the nearest reference may be chosen
on the grid and two distinct balanced labelings differ on
at least two panels.

[Polar-grid pilot and directed projection calculation](three_cell_exact_kernel_core_pilot.py)

## An exact obstruction to a generic projection charge

Let \(P\) be panel averaging on the two-annulus, twelve-sector
grid. For the normalized linear Hermite \(H(x)=x_1\) set
\(g=(I-P)H\). Since \(Pg=0\),
\[
 \langle g,(T_r-PT_rP)g\rangle
   =\langle g,T_rg\rangle
   \ge r\langle g,H\rangle^2
   =r\|g\|_2^4 .
\]
Thus \(\|T_r-PT_rP\|_{\rm op}\ge r\|g\|_2^2\).
The linear projection loss is explicit. Write
\(J(q)=\int_{\{R\ge\sqrt{-2\log q}\}}R\,d\gamma_2\), with
\(R=|x|\). The conditional radial means in the two annuli
are \(m_-=2[J(1)-J(1/2)]\) and \(m_+=2J(1/2)\). The
average squared cosine of their twelve sector centers is
\(1/2\), and their angular mean factor is
\(\sin(\pi/12)/(\pi/12)\). Consequently
\[
  \|g\|_2^2=1-\frac{m_-^2+m_+^2}{4}
                         \left(\frac{\sin(\pi/12)}{\pi/12}\right)^2
            =0.098580830767\ldots .
\]
For balanced label vectors, multiplying the operator-norm
error by \(2/3\) gives the standard generic projection charge.
The directed lower bounds on that charge are \(0.05914\)
at \(9/10\) and \(0.06243\) at \(19/20\).
Both exceed the observed grid comparison margin. This
obstruction concerns that generic error bound, independently
of how accurately the grid optimization is solved.
A relative transfer estimate such as (B17), or a richer
projection that retains within-panel linear Hermite data,
can avoid this specific linear-mode error.

## An exact upper bound on the margin near the local basin

An absolute strict margin for all balanced partitions outside
an orbit-distance cutoff \(\delta\) is at most \(2\delta^2\)
for sufficiently small \(\delta\), uniformly in \(0<r<1\).
To prove this, rotate the reference simplex by \(+\varepsilon\)
inside the median Gaussian disk and by
\(-\varepsilon\) outside it. Each slice remains exactly
balanced. The nearest simplex orbit distance is
\(\delta=3\varepsilon/(2\pi)\) for \(0<\varepsilon<\pi/3\).
Indeed the two rotated simplexes are separated by \(2\delta\)
in label distance and have equal radial weights. The triangle
inequality gives \(\delta\) as a lower bound for any fixed
reference, and the unrotated reference attains it.

Only mixed-radius pairs lose agreement. Write
\(a=2\pi/3\) and
\[
 A_\kappa(\alpha)
   =\int_{-\pi}^{\pi} e^{\kappa\cos\theta}
           \left(1-\frac{|\theta-\alpha|_{\rm circ}}{a}\right)_+
                   \frac{d\theta}{2\pi}.
\]
The distributional second derivative of the angular
tent gives
\[
 A_\kappa''(\alpha)
  =\frac{e^{\kappa\cos(\alpha+a)}+
         e^{\kappa\cos(\alpha-a)}-2e^{\kappa\cos\alpha}}{2\pi a}.
\]
In particular \(-A_\kappa''(\alpha)\le e^\kappa/(\pi a)\).
Evenness makes the first derivative vanish at zero.
Taylor's formula at the relative rotation \(2\varepsilon\),
followed by integration over the two ordered mixed-radius
regions, gives
\[
 S_r(T)-S_r(A^\varepsilon)
     \le\frac83\,\delta^2 I_r,\qquad
 I_r=\frac1d\int_{t<\log2<s}
             \exp\!\left(-\frac{t+s-2r\sqrt{ts}}d\right)\,dt\,ds,
        \quad d=1-r^2 .
\]
To bound \(I_r\), set \(x=\sqrt t,y=\sqrt s\) and \(v=y-x\) on
the mixed-radius region. For fixed positive \(v\), the interval
of possible \(x\) has length at most \(v\).
The exponential splits as \(e^{-v^2/d}e^{-2xy/(1+r)}\).
Using \(xy e^{-2xy/(1+r)}\le(1+r)/(2e)\) and the radial
Jacobian \(4xy\) gives \(I_r\le(1+r)/e\).
Therefore the deficit is at most \(16\delta^2/(3e)<2\delta^2\).

The mixed-radius integral also gives the exact second-order
coefficient by replacing \(e^\kappa\) by
\(e^\kappa-e^{-\kappa/2}\) in the upper-bound calculation.
Floating-point integration yields \(1.6694\) at \(9/10\)
and \(1.7612\) at \(19/20\), in units of \(\delta^2\).

The exact-kernel winner basin (LW3) excludes non-simplex
winners at aligned label distance at most \(10^{-1157}\)
on \([0.9,0.95]\). Its compact-core companion (LW5)
retains a relative error against the exact score cost.
The separate explicit \(3/4\) signed result
gives an aligned first-regret cutoff \(1/6400000000\) at
its stated rate. It does not transfer a radius to \(9/10\)
or \(19/20\).

The twist bound shows that an absolute test of all distant
competitors down to, for example, \(\delta=10^{-8}\)
can have margin at most \(2\cdot10^{-16}\), even with
the exact Gaussian kernel. The width restriction and finite
projection of the pilot cannot provide this margin.
A test restricted to actual score winners may avoid this
particular family of nonstationary transfers.

[Effective local comparison (B15)](POSITIVE_CORRELATION_CONTINUATION.md#an-effective-local-radius-from-truncated-normal-flux) ·
[Explicit local signed radius at three quarters](THREE_CELL_SIGNED_CONTACT_NORMALIZED_LOCAL.md)


## Effective bounded score-winner geometry at the two rates

Let \(A\) be an adjusted-score winner at \(r\) and align a reference
simplex \(T\). Write \(\delta=\gamma_2(A\ne T)\), \(d=1-r^2\),
and \(e_i=1_{A_i}-1_{T_i}\). The exact planar Mehler kernel
completed as a square in its source variable gives
\[
  \sup_y M_r(x,y)=d^{-1}e^{|x|^2/2},\qquad
  \sup_y |\partial_v M_r(x,y)|
       \le d^{-1}e^{|x|^2/2}
                (|x|+(ed)^{-1/2})\quad (|v|=1).
\]
Here \(e\) inside \((ed)^{-1/2}\) is the exponential constant.
For the derivative, write \(y=x/r+w\).
The derivative factor is \(v\cdot x+(r/d)v\cdot w\), and the
source Gaussian decays as \(e^{-r^2|w|^2/(2d)}\).
Its maximum weighted linear factor is \((ed)^{-1/2}\).
Since the signed pair transfer has total absolute mass at most
\(2\delta\), these estimates control the pair score deviations
and all their directional derivatives on each fixed ball.

On a forward reference facet use tangent coordinate \(s\in[1,2]\)
and normal coordinate \(0\le t\le1/10\) into the \(i\) side.
The reference score gap is at most \(k_r t\), where
\(k_r=\sqrt{2/\pi}\,r/\sqrt d\). This follows by omitting the
spectator restriction in the one-dimensional pair score
integral. If the centered price difference \(\beta_i-\beta_j\)
is larger than the score perturbation plus \(k_r\ell\), then
\(A_i\) loses on the whole strip of width \(\ell\le1/10\).
Its mass is at least \(c\ell\), where
\(c=e^{-401/200}/(2\pi)\).
For \(\delta<c/10\), applying the same argument on either
side gives
\[
  |\beta_i-\beta_j|\le C_\beta(r)\delta,\qquad
  C_\beta(r)=2e^{401/200}/d+k_r/c .                              \tag{ECP1}
\]
Indeed a width above \(1/10\) would force a mismatch exceeding
\(\delta\). For any smaller width the strip estimate bounds
the price excess by \(k_r\delta/c\).

For a reference winner \(T_i\), the pair score difference
toward \(j\) is at least
\[
        g_r(a)=\tfrac12\big[\Phi(2r a/\sqrt d)-1/2\big],
\]
where \(a\) is the signed distance to their reference plane.
In the exact pair score integral (CT2), restrict the integrating
normal variable to \(v\ge (r/\sqrt d)a\) and use that the
conditional spectator factor is then at least \(1/2\).
Consequently every actual transfer in \(B_R\) is within the
strip in which
\[
            g_r(a)\le \delta(2e^{R^2/2}/d+C_\beta(r)).           \tag{ECP2}
\]
This uses the actual adjusted winner equation, not an unrestricted
partition regularity assumption.

Take \(\delta\le10^{-6}\) and \(R=3\). The directed checker bounds
the strip widths by \(H=3/2000\) at \(r=9/10\) and \(H=1/500\)
at \(r=19/20\). On each forward ray collar
\(1/125\le s\le299/100\), \(|t|\le H\), the third label cannot
be a winner. In fact the reference winner there has distance at
least \((\sqrt3/2)s-H/2\) to its plane against the third label,
and the checker applies the same \(g_r\) bound to that
distance. At \(t=\pm H\) the winning pair has the two
opposite labels by (ECP2). Its reference normal derivative
is at least \((r/\sqrt d)\phi(rH/\sqrt d)\), by the derivative
formula in (CT3) with nonnegative tangent coordinate.
The reference tangent derivative has absolute value at most
\((r^2/d)H/\pi\): differentiate the spectator factor in the
pair score integral, bound its derivative by \(\phi(0)\),
and bound the remaining integral by
\(2\Phi(r|t|/\sqrt d)-1\).
The directed pair derivative perturbation bounds are
\(0.00417\) and \(0.00913\), respectively.
The nonzero normal derivative then gives a unique pair tie
graph along each collar, with the slopes bounded in the checker.

There is also a unique transverse triple point in \(B_3\) at
each of these two rates under the same label-distance condition.
Use the pair-score map with two contrasts \(i,3\) for \(i=1,2\).
Its reference Jacobian at zero has smallest singular value
\((r/\sqrt d)3/(4\sqrt\pi)\), by the simplex centroids.
The operator norm of the reference pair-map Hessian is bounded
by \(2r^2/d\), since for unit \(a,b\),
\(\mathbb E[(Z\cdot a)(Z\cdot b)-a\cdot b]^2\le2\).
The checker uses this and the score gradient error to show
that subtracting the actual pair map times the inverse reference
Jacobian from the identity is a contraction of the closed
ball of radius \(1/100\) into itself. Its center displacement
is bounded using (ECP1). The fixed point is rank two.
Outside that ball, a reference winner in \(B_3\) has at least
one pair-plane distance at least \(1/200\).
Equation (ECP2) therefore excludes a triple tie there.
These are bounded chart estimates conditional on label proximity.
A global exterior comparison and a local coercivity step are
still required to conclude winner isolation.

[Exact three-cell pair scores (CT2)–(CT3)](THREE_CELL_CORRELATION_CONTACT.md#pointwise-score-growth)


## Relative tail compression for the joint core comparison

One can reduce the core radii in (LW11) from \(36,50\) to \(22.5,31\),
respectively. The resulting comparison keeps the two core loss
coefficients of (LW11) and uses the same candidate in the core features,
winner restrictions and exterior term. A separate application excludes
every partition whose defects lie outside \(B_8\) on \([0.90,0.91]\)
or outside \(B_{12}\) on \([0.90,0.95]\).
[The previous relative comparison, LW11](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md#a-smaller-feature-space-for-the-compact-core)

Write \(f=1_A-1_T\) as a label vector. Let \(D\) be a subset of its
transfer set contained in \(\{|x|\ge R\}\) with \(R\ge4\), and
write \(f_D=f1_D\). Define the uncentered interaction \(Q_r(g)
=\sum_i\langle g_i,T_r g_i\rangle\), its version \(\widetilde Q_r(g)\)
with constants removed, and the score regret \(L_D\) over \(D\).
For \(9/10\le r\le b\le19/20\), put
\[
  \lambda_b^2=(1-b^2)/b,\qquad
  \Lambda_b(R)=\frac{10}{9}
       \exp\left(-\frac{1-b}{2(1+b)}R^2\right).
\]
Then, with \(H=2/5\),
\[
 \widetilde Q_r(f_D)\le Q_r(f_D)\le k_b(R)L_D,\qquad
 k_b(R)=\Lambda_b(R)\left[
    \frac{6e^{H^2/4}}{(29/20)\sqrt{2\pi\lambda_b^2}}+\frac{200}{49}
                          \right].                              \tag{ECP3}
\]

To prove the regret bounds used in (ECP3), take an ordered transfer
from reference label \(i\) to assigned label \(j\). Use tangential
coordinate \(s\) on the outward reference ray and inward normal depth
\(t\ge0\), so \(s\ge-t/\sqrt3\). For \(t\le3/2\) and \(|x|\ge4\)
this implies \(s\ge3\). In the reflected score integral on \(T_i\),
restrict to nonnegative tangential coordinates. The integrand in
that sector is nonnegative, and the restricted region is exactly
the quadrant of nonnegative tangent and normal coordinates.
The gap is therefore at least
\[
        \Phi(rs/\sigma)\,[2\Phi(rt/\sigma)-1],
               \qquad \sigma=\sqrt{1-r^2}.
\]
The first factor exceeds \(0.99\). Concavity of the second factor
on \(t\ge0\) gives the margin \((29/20)t\) for \(0\le t\le H\).
For \(H<t\le3/2\) this lower bound at \(H\) already exceeds \(49/100\).
For \(t>3/2\), the conditional probability of leaving \(T_i\) is
at most \(\overline\Phi(rt/\sigma)+1/2\), by the two halfspace
conditions for \(T_i\). Also \(T_r1_{T_j}(x)\le\overline\Phi(rt/\sigma)\).
The gap again exceeds \(49/100\).

Conjugating \(T_r\) by multiplication by \(\sqrt{\phi_2}\) gives
the Lebesgue kernel
\[
   \frac1r \exp\left(-\frac{1-r}{4(1+r)}(|x|^2+|y|^2)\right)
                K_{\sqrt{(1-r^2)/r}}(x-y),
\]
where \(K_\lambda\) is the planar Gaussian density with covariance
\(\lambda^2 I\). On the exterior the prefactor is at most \(\Lambda_b(R)\).
The convolution by \(K_\lambda\) is an \(L^2\) contraction.
On deep transfers, apply these bounds to the absolute values of
the conjugated components. Since the squared label vector on
every transfer is two, their squared \(Q_r\) energy norm is
at most \(\Lambda_b(R)(200/49)L_{D,d}\).

For a thin ordered transfer \(F\), let
\(a(s,t)=1_F(s,t)\sqrt{\phi_2(s,t)}\). On a fixed fiber,
the ratio \(a(s,u)/a(s,t)\) for \(0\le u<t\le H\), with both points
in \(F\), is at most \(e^{H^2/4}\). Integrating the two
triangles of the squared fiber integral gives
\[
       \left(\int a(s,t)\,dt\right)^2
            \le 2e^{H^2/4}\int t\,a(s,t)^2\,dt .
\]
Bound the normal factor of \(K_{\sqrt{(1-r^2)/r}}\) by
\(1/\sqrt{2\pi\lambda_b^2}\) and use tangential \(L^2\)
contraction. Thus the scalar \(Q_r\) for this ordered transfer
is at most \(2e^{H^2/4}\Lambda_b(R)\) times its regret divided
by \((29/20)\sqrt{2\pi\lambda_b^2}\).
To sum the thin ordered transfers, group the two directions of each
unordered edge with opposite signs. The \(T_{\sqrt r}\)-images
of the two indicators are nonnegative, so subtracting them costs
at most the sum of their squared norms. The map from the three
signed edge coordinates to label coordinates has squared norm
three, since its incidence matrix times its transpose is
\(3I-\mathbf1\mathbf1^{\mathsf T}\). This yields the thin part
of (ECP3). The triangle inequality and Cauchy–Schwarz across
the two loss shares \(L_{D,s}\) and \(L_{D,d}\) give (ECP3).

The estimate also applies to fractional assignments. Use the
label probability on an ordered transfer as its transfer density
\(p_{ij}\in[0,1]\). The deep squared label vector on reference
cell \(i\) is at most \(2\sum_j p_{ij}\), by the convexity of
squared norm and \(\sum_j p_{ij}\le1\). On a thin fiber the bound
on the product of two conjugated transfer densities follows from
\(p_{ij}(s,u)\le1\). It gives the same right side with
\(t\,p_{ij}(s,t)\phi_2(s,t)\) in place of \(t\,a(s,t)^2\).
The omission estimates of (LW11) use the identical bounds on
fractional transfers and the density bound \(0\le p_{ij}\le1\)
in their one-sided fiber estimate.

For a partition whose changes all lie outside \(B_R\), the exact
deficit \(2L_D-Q_r(f_D)\) is positive whenever \(k_b(R)<2\)
and the changed set has positive measure. This application does
not require balance. The directed upper bounds are \(1.977\)
at \(R=8,b=0.91\) and \(1.657\) at \(R=12,b=0.95\).

For the general balanced comparison write \(f_c=f1_{B_R}\),
\(f_o=f-f_c\), with corresponding losses \(L_c\) and \(L_o\).
In the centered Mehler feature space, Young's inequality for
any \(\epsilon>0\) gives
\[
 Q_r(f)\le(1+\epsilon)\widetilde Q_r(f_c)
          +(1+\epsilon^{-1})\,k_b(R)L_o.                          \tag{ECP4}
\]
Here balance gives \(Q_r(f)=\widetilde Q_r(f)\).
For the following comparison take \(\epsilon=1/20000\). Retaining the
core quadratic in (ECP4) avoids replacing it by a uniform
multiple of the core regret. Use the same segmented projection
\(V_r\) as in (LW11). Its omitted interaction costs at most
\(10^{-4}L_{c,s}+L_{c,d}/10\), with the \(s,d\) split of
(LW11) at depth \(3/25\). Since
\(2/(1+\epsilon)-10^{-4}>1.9998\) and
\(2/(1+\epsilon)-1/10>1.8999\), the exact deficit satisfies
\[
 \begin{split}
 S_r(T)-S_r(A)\ \ge\ &(1+\epsilon)
     [1.9998 L_{c,s}+1.8999 L_{c,d}-\mathcal Q_{V_r}(f_c)]\\
     &+m_b L_o, \qquad
 \begin{array}{c|c|c}
 b & R & m_b\\\hline
 0.91&22.5&0.82\\
 0.95&31&1.06
 \end{array}                                                     \tag{ECP5}
 \end{split}
\]
The last coefficients use (ECP3) and directed upper bounds
for \(k_b(R)\). In both bands the Gaussian area outside the
new core remains below half the local entrance from (DT3).
Thus the same distant cutoff gives a positive core mismatch
lower bound. The common-price restrictions apply on the
smaller core. The uniform strict sign of its joint assignment
comparison is still an open obligation.

[Exact layered entrance](THREE_CELL_LAYERED_TRANSFER_BASIN.md)
· [Common-price constraints](THREE_CELL_SQ1_COMMON_PRICE_MASKS.md)
· [Directed exterior comparison](check_three_cell_exterior_core_compression.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_exterior_core_compression.py
~~~
