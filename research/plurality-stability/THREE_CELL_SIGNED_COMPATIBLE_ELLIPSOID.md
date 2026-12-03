# Compatible assignment bounds with the signed residual ellipsoid

The priced radial comparison can retain its full stage-updated
ellipsoid while testing actual angular assignments. The resulting
support problem has a negative quadratic in the local width and a
single angular assignment shared by all three labels. Its positive
finite-dimensional terms admit a complete interior cover using
priced inequalities at vertices and an explicit interpolation error.

[Current ellipsoid](THREE_CELL_ELLIPSOIDAL_PHASE_COVER.md)
· [Compatible angular features](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)

## Why the constrained cover applies

Chen et al. reduce their Boolean entropy inequality to an infimum over
joint distributions with two prescribed means and two prescribed mean
entropies. Their certificate uses analytic regions together with a finite
cover of the constrained interior. The support inequalities in §15.6
apply to the same constrained functional at both endpoints. Sections
15.7–15.8 and S.30.2 describe how rejected boxes, verified boxes and the
analytic regions cover the domain. This suggests using one joint
functional across each PIS certificate cell and specifying every owner
of a boundary. [Chen et al., §§1.1, 15.6–15.8 and S.30.2](https://arxiv.org/pdf/2609.24931v2)

A direct conditional Bellman transfer is ruled out by (BL5)–(BL7).
A balanced facet variation can keep both observed label vectors and
finitely many heat-time derivatives fixed while improving conditional
agreement. For finite spatial jets the first-order variation rules out
a locally Lipschitz bound sharp at the simplex. The certificate below
uses ordinary Gaussian balance, the radial residual and angular test
moments of one **global** assignment. Neither its support inequality nor
its interpolation is asserted after conditioning at a pair of Brownian
observations.
[Local Bellman obstruction](GAUSSIAN_BELLMAN_LOCAL_STATE_RIGIDITY.md)

## Joint functional and local width price

Work at a fixed \(0<r<1\). Let \(f(t,\theta)\in\Delta_3\) be an
assignment with ordinary Gaussian balance. Write \(p(t)=\int f(t,\theta)
\,d\sigma(\theta)\), \(z=p-p_*\), \(p_*=(1/3,1/3,1/3)\), and let
\(H=L^2(W,dn)\) be the current radial space. Let \(P\) be the
orthogonal projection off the modal and balance directions, and \(C\)
the finite radial feature operator of that same stage. Suppose the
current parallel-label ellipsoid is
\[
 \mathcal E(z):=R^2-\sum_i
     \left\langle P(z_i-z_{c,i}), (bI-PC C^*P)P(z_i-z_{c,i})
     \right\rangle_H\ge0,\qquad bI-PC C^*P\succ0
     \ \text{on }\operatorname{ran}P .                              \tag{SE1}
\]
The center and radius may be chosen for an entire modal
chamber if (SE1) is proved uniformly there. The exact centered
ellipsoid is included. Bounds obtained by replacing its norm by
a scalar multiple of the \(H\)-norm are unnecessary here.
For \(\tau\ge0\), expand
\[
 \tau\mathcal E(z)=\tau R^2-\tau b\|z-z_c\|_H^2
       +\tau b\|(I-P)(z-z_c)\|_H^2
       +\tau\|C^*P(z-z_c)\|^2 .                                     \tag{SE2}
\]
Vector-valued norms in (SE1)–(SE2) sum over the labels. The
first norm on the right of (SE2) is a negative pointwise
quadratic. The other two norms are finite-dimensional and
belong to the same assignment.

Here is a version with a relative Hermite tail. Fix a reference
simplex \(T\), use \(e=f-1_T\), and set
\(d_T(f)=1-\int\sum_i f_i1_{T_i}\,d\gamma_2\). For a real
orthonormal Hermite basis \((H_\alpha)\) put
\[
 \Phi_N(f)=\bigl(r^{|\alpha|/2}\langle e_i,H_\alpha\rangle
                \bigr)_{i,\ 1\le|\alpha|\le N}.
\]
The exact signed deficit identity and
\(\|e\|_2^2\le2d_T(f)\) give
\[
 S_r(f)-S_r(T)
 \le \mathcal L(f)+\|\Phi_N(f)\|^2,\qquad
 \mathcal L(f)=2\langle e,T_r1_T\rangle+2r^{N+1}d_T(f).                \tag{SE3}
\]
The inequality for \(\|e\|_2^2\) uses \(\sum_i f_i^2\le1\)
pointwise. The degree-zero tail is absent by balance.
Equivalently one can use the finite compatible polar features
of (GAC14) and the uniform positive tail of (GAC15), with the
corresponding affine term in place of \(\mathcal L\).
[Signed deficit identity](THREE_CELL_SIGNED_CONTACT_TEST.md)

For a fixed \(\tau\), define the single affine feature vector
\[
 U(f)=\bigl(\Phi_N(f),\sqrt{\tau b}\,(I-P)(z-z_c),
                    \sqrt{\tau}\,C^*P(z-z_c)\bigr).
\]
Choose an orthonormal basis for the finite space in the middle
component. Adding (SE2) to (SE3) bounds the stability excess
for every candidate in (SE1) by
\[
 \mathcal L(f)+\tau R^2-\tau b\|z-z_c\|_H^2+\|U(f)\|^2.              \tag{SE4}
\]
Auxiliary directions \(v\) represent the positive square by
\(\|U(f)\|^2=\sup_v (2v\cdot U(f)-\|v\|^2)\), with maximizer
\(v=U(f)\). At fixed \(v\), all dependence on \(f\) other than
the negative quadratic in (SE4) is linear. Retain the same
balance prices and modal support constraints in this linear part.
For example, for a known modal moment \(m(f)\in K\) one may add
\(h_K(\eta)-\eta\cdot m(f)\) with any price \(\eta\) and
compact \(K\). For an exact moment, \(K\) is a singleton.

In radial coordinates write the affine part, after adding any
such prices, as a constant plus the integral of
\(\int G(t,\theta)\cdot f(t,\theta)\,d\sigma(\theta)+q(t)\cdot p(t)\)
against \(dn\). Write \(c(t)=p_*+z_c(t)\), which need not lie in
the label triangle. An arbitrary measurable angular price
\(\xi(t)\in\mathbb R^3\) gives the upper bound on the
pointwise optimized integrand
\[
 \int\max_i(G_i(t,\theta)-\xi_i(t))\,d\sigma(\theta)
 +\max_{p\in\Delta_3}\bigl[
    (q(t)+\xi(t))\cdot p-\tau b W(t)|p-c(t)|^2\bigr].                \tag{SE5}
\]
The first term assigns a single winning label at each angle.
In particular it is valid for simultaneous linear probes from
several different harmonics. The second term uses the same
label triangle and the full negative width penalty. For
\(D=\tau b W(t)>0\) and \(g=q+\xi\), it equals
\[
       g\cdot c+\frac{|g|^2}{4D}
       -D\,\mathrm{dist}\bigl(c+g/(2D),\Delta_3\bigr)^2 .
\]
For \(D=0\) it is \(\max_i g_i\). Compute the projection by
testing the faces of the triangle. Thus directed quadrature
can verify any proposed price over radial panels, without
certifying convergence of an optimizer.

At each radius the infimum of (SE5) over \(\xi\) is the
exact support with the negative quadratic. To see this,
introduce a copy of the width as a free point in \(\Delta_3\)
and impose equality with the mean of the angular assignment.
The attainable angular score and mean have a compact convex
joint body, by weak-star compactness of fractional assignments.
With the copy of the width independent in the triangle,
the difference of the two widths contains a neighborhood of
zero in the centered label plane. The value function for a
prescribed difference is concave, is finite on its domain and
has a supporting hyperplane at zero. The resulting price makes
(SE5) an equality there. This exactness concerns only the
local angular optimization and does not require the global
ellipsoid inequality to have positive slack.

## Complete cover of the auxiliary directions

Fix the definitions of the current row, \(\tau\), the feature
map and the candidate chamber throughout an auxiliary cell.
Let \(B(v)\) be a verified upper bound at a vertex \(v\) on
\[
 \sup_f\bigl[\mathcal L(f)+\tau R^2-\tau b\|z-z_c\|_H^2
                  +2v\cdot U(f)-\|v\|^2\bigr],                   \tag{SE6}
\]
where the supremum has the ordinary balance and modal
constraints. The bounds may use different admissible prices at
different vertices. If \(v=\sum_j\lambda_j v_j\) is a convex
combination of the vertices, the expression in (SE6) at \(v\)
is bounded by
\[
 \sum_j\lambda_j B(v_j)+\sum_j\lambda_j|v_j-v|^2.                  \tag{SE7}
\]
This follows by expanding the square in \(v\) before taking
the supremum. On a box \(\prod_k[a_k,b_k]\), use product
barycentric weights. The last term is exactly
\(\sum_k(v_k-a_k)(b_k-v_k)\), at most
\(\frac14\sum_k(b_k-a_k)^2\). On a simplex the exact term is
\(\sum_{j<k}\lambda_j\lambda_k|v_j-v_k|^2\).
Consequently a finite collection of covered cells containing every
possible \(U(f)\) establishes strictness if their upper bounds in
(SE7) are all negative. A parent cell can first be contracted by
directed linear support inequalities on \(U(f)\). No candidate
can be discarded merely because a numerical optimizer omits it.

For a correlation band the vertex certificates themselves need
uniform upper enclosures with exactly the same definitions under
the parameter variation. Formula (SE7) applies at each rate
pointwise and introduces no assumption about convexity in
correlation. Analytic regimes can own boundary cells only
where their precise hypotheses hold.

## Eliminate the radial feature directions by a signed price

Only the angular or Hermite head needs an exterior direction
cover. For a fixed head direction \(v\), set \(x=P(z-z_c)\),
and write \(B=bI-PC C^*P\) on \(\operatorname{ran}P\).
Take any \(0<\delta<\lambda_{\min}(B)\) and a price
\(w\in(\operatorname{ran}P)^3\). Completing the square gives
\[
 -\tau\langle x,Bx\rangle
 \le -\tau\delta\|x\|_H^2-2\tau\langle w,x\rangle_H
       +\tau\langle w,(B-\delta I)^{-1}w\rangle_H .                 \tag{SE8}
\]
The term \(-\tau\delta\|x\|_H^2\) is retained. The final
term is a scalar that can use the directed finite resolvent
of the current row with \(b-\delta\) in place of \(b\).
For a proposed approximate inverse \(g\) and a lower bound
\(B-\delta I\succeq\delta_0 I\), the residual correction is
\(\|w-(B-\delta I)g\|_H^2/\delta_0\).
The price term costs a single additional linear radial probe.

If the balance and modal moments are fixed, then
\(c_{\parallel}=\|(I-P)(z-z_c)\|_H^2\) is known.
Replace \(-\delta\|x\|_H^2\) in (SE8) by
\(-\delta\|z-z_c\|_H^2+\delta c_{\parallel}\).
This is exactly the local quadratic used in (SE5), with
\(\delta\) in place of \(b\). On a modal cell, a directed
upper bound on \(c_{\parallel}\) suffices. For example, take
\(z_c\) with modal head equal to the center of the cell and
with the correct ordinary balance. If the cell lies in an
\(H\)-orthonormal modal ball of radius \(h\), the charge is at
most \(\tau\delta h^2\). This allows the rule (SE7) to use
\(U(f)=\Phi_N(f)\) alone. There is no auxiliary cover for
\(C^*P(z-z_c)\).

The field price can preserve the entire residual metric.
At fixed \(v\), let \(\mathcal A_v(f)\) be the affine expression
\(\mathcal L(f)+2v\cdot\Phi_N(f)-|v|^2+\tau R^2\).
Use the convex feasible class \(\mathcal C\) of balanced
fractional assignments with an exact modal head or a closed
convex modal cell, before imposing (SE1). Then
\[
\begin{split}
 \sup_{f\in\mathcal C}\big[
   \mathcal A_v(f)-\tau\langle x,Bx\rangle_H\big]
  =\inf_{w\in(\operatorname{ran}P)^3}\sup_{f\in\mathcal C}
   \big[\mathcal A_v(f)-\tau\delta\|x\|_H^2
       -2\tau\langle w,x\rangle_H
       +\tau\langle w,(B-\delta I)^{-1}w\rangle_H\big].              \tag{SE9}
\end{split}
\]
For a nonempty class the left side has a maximizer \(f_0\).
Indeed the assignments are weak-star compact. The radial width
map is weakly continuous into \(H\), since every test
\(W h\), \(h\in H\), is integrable when \(\int W\,dn<\infty\).
The linear scores are integrable and the negative norm is
weakly upper semicontinuous. Choose \(w=(B-\delta I)x(f_0)\).
The two concave objectives then agree in value and first
variation at \(f_0\). The derivative towards any point of the
convex feasible class is nonpositive by maximality for the
left side. Concavity gives maximality for this choice on the
right side as well. Inequality (SE8) gives the other
direction. This argument includes maximizers on the boundary
of the feasible class.

The purely angular version even allows different multipliers
\(\tau\ge0\) at different vertices. For a candidate in (SE1),
each priced vertex bound is an upper bound on the same
unpenalized expression
\(\mathcal L(f)+2v\cdot\Phi_N(f)-|v|^2\).
Interpolate those bounds using (SE7) for this unpenalized
expression. No feature coordinates change with \(\tau\).
This choice would change the feature definition in (SE4),
where a common \(\tau\) is required.

A numerical solver can propose the price \(w\) separately
at each auxiliary vertex. A certificate uses only the
directed inverse correction, the local triangle projection
and the angular highest-score integral. Replacing the exact
modal projection cost by its upper bound on a cell and using
finitely many proposed prices may weaken this computation.
Identity (SE9) identifies the full-metric target and ensures
that eliminating the radial feature directions itself adds
no relaxation error.

## Current proof scope

The result gives an upper bound and a replay rule for a
modal cell. With (SE8), it requires a verified cover of its
modal range and genuine angular or Hermite heads. The local simplex comparison can supply an
analytic owner near the simplex orbit, and the explicit near-one
theorem supplies a terminal interval. No complete compatible
cover between these owners has been certified. In particular
(SE3) alone cannot settle arbitrarily close competitors, and
allowing different angular assignments for different probes in
(SE5) would discard the compatibility used here.
[Explicit near-one endpoint](THREE_CELL_NEAR_ONE_NUMERIC_THRESHOLD.md)
