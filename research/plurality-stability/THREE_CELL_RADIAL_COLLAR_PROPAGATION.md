# Stationary annular collars from noise-scale radial agreement

For actual near-one maximizers, the stationary winner equations promote
noise-scale agreement of typical circular slices to three smooth interfaces
on a whole collar around each good radius. The collar has fixed width in
noise units. Their template orientations can all be compared to one
macroscopic reference. A conditional slope estimate below handles longer
gaps that already have a coarse binary graph.

[Integrated angular coherence](THREE_CELL_NOISE_SCALE_ANGULAR_COHERENCE.md)
· [Quantitative global radial mismatch](THREE_CELL_QUANTITATIVE_RADIAL_COHERENCE.md)

## Three graphs on every good collar


Write \(s=\sqrt{1-\rho^2}\), \(D(R,U)=\|F_R-F_U\|_{L^1(\sigma_{\rm circ};\ell^1)}\), where circular measure has mass one, and choose a consecutive arc approximant \(J_R\) of label mismatch \(d(R)\) on the circle. Let \(C_R\) be the conical partition with slice \(J_R\) at every radius. For \(I=[m,M]\subset(0,\infty)\) set
\[
q_s(R)=\min(1,d(R)/s)+{\mathbb E}[\min(1,D(R,U)/s)\mid R],\qquad
\zeta_s(R)=Kq_s(R)+\exp(-m^2/(32s^2)),
\quad K=\max\{\exp(2),\pi\sqrt{2\exp(1)}M,1\}.
\]
In this formula the exponentials use Euler's number. Assume \(s\le1\) and \((1-\rho)M\le m/4\).

For every label and receiver \(x\) on the circle of radius \(R\in I\),
\[
T_\rho |1_{A_i}-1_{C_{R,i}}|(x)\le \zeta_s(R).
\]
Indeed \(U\notin[m/2,2M]\) implies \(|Y-\rho x|\ge m/4\), whose conditional probability is at most \(\exp(-m^2/(32s^2))\). Otherwise the conditional angular density relative to uniform is at most \(K/s\). Its parameter is \(\kappa=\rho RU/s^2\). When \(\kappa<1\) use the ratio bound \(\exp(2)\). For \(\kappa\ge1\), integrate its numerator on \(|t|\le1/(2\pi\sqrt{\kappa})\) in the normalized circular coordinate. On this interval \(\exp(\kappa\cos(2\pi t))\ge\exp(\kappa-1/2)\), so the density is at most \(\pi\sqrt{\exp(1)\kappa}\le K/s\). Given \(U\), the label mismatch is at most \(\min(1,(K/s)(d(R)+D(R,U)))\le K[\min(1,d(R)/s)+\min(1,D(R,U)/s)]\).

For \(|x'-x|\le Ls\), every standard multi-index \(\alpha\) satisfies
\[
 s^{|\alpha|}|\partial_{x'}^\alpha T_\rho (1_{A_i}-1_{C_{R,i}})(x')|
 \le
 e^{L^2/2}\left[\sum_{\eta\le\alpha}
 \binom{\alpha}{\eta}^2L^{2|\alpha-\eta|}\eta!\right]^{1/2}
 \sqrt{\zeta_s(R)} .
\]
In particular the derivative constants of orders 0, 1, and 2 can be taken to be \(e^{L^2/2}\), \(e^{L^2/2}\sqrt{1+L^2}\), and \(e^{L^2/2}\sqrt{2+4L^2+L^4}\), respectively. To see the formula, express the derivative against \(Z\sim N(0,I_2)\) centered at \(\rho x\), using \(\rho^{|\alpha|}H_\alpha(Z-v)\exp(v\cdot Z-|v|^2/2)\) with \(v=\rho(x'-x)/s\). Cauchy–Schwarz and \(|1_{A_i}-1_{C_{R,i}}|^2=|1_{A_i}-1_{C_{R,i}}|\) leave the square moment of this Hermite factor. Translation by \(2v\) in the Gaussian integral and Hermite orthogonality give exactly \(e^{|v|^2}\sum_{\eta\le\alpha}\binom\alpha\eta^2v^{2(\alpha-\eta)}\eta!\), after dropping the prefactor \(\rho^{2|\alpha|}\le1\).

For a stationary winner with price vector \(\beta\), also assume \(J_R\) has all three widths at least \(1/4\). Fix \(L\ge1\), let \(R'\) range over \([R-Ls,R+Ls]\), and require \(Ls\le m/2\). Near each of the three reference rays, say within angular distance \(\pi/8\), the cone agrees with its binary model on the physical ball centered at \(\rho x'\) of radius \(h=m\sin(\pi/8)/4\), provided \(\rho\ge1/2\). The three rays have mutual angular separation at least \(\pi/2\); the supplementary halfplane ray is also outside this ball. The comparison of each conical score and its binary score costs at most \(\exp(-h^2/(2s^2))\) in value and \(\exp(-h^2/(4s^2))\) in each noise-scale directional gradient at \(x'\), by the Gaussian tail and Cauchy–Schwarz. Likewise the pure label model is valid in a ball of radius \(h\) if the angle of \(x'\) is at least \(\pi/8\) from every reference ray.

Define the uniform error
\[
\omega= 2e^{L^2/2}\sqrt{1+L^2}\sqrt{\zeta_s(R)}
       +2e^{-h^2/(4s^2)}+\max_{i,j}|\beta_i-\beta_j|.
\]
It bounds the error in every adjusted pair score and every noise-scale directional derivative, in each relevant model region. If \(s\le m\sin(\pi/8)\) and \(\omega\le1/100\), each microscopic ray tube \(\{|\theta-\theta_0|<\pi/8,\ |n\cdot x'|\le s/2\}\) contains exactly one active tie at every \(R'\); there are no other active ties in the collar. Indeed the binary pair gap is \(2\Phi(\rho\, n\cdot x'/s)-1\), with endpoint gap magnitude at least \(2\Phi(1/4)-1>0.19\), and its angular derivative divided by \(R'/s\) is at least \(\cos(\pi/8)\phi(1/2)>0.32\) inside the tube. The winning binary label has score advantage at least \(1/2\) over the binary spectator, before the error. This proves signs outside the tube, strict angular monotonicity inside, and a unique smooth graph by the implicit function theorem. For the graph \(\theta_j(R')\),
\[
\frac{R'|\theta_j(R')-\theta_{0,j}|}{s}\le 4\omega,\qquad
R'|\theta_j'(R')|\le 20\omega.
\]
Use the angular derivative lower bound \((R'/s)0.3\) for the displacement. At the root, the radial derivative times \(s\) is bounded by \(\omega+2\rho\phi(0)|\sin(\theta_j-\theta_{0,j})|\le5\omega\) since the angular displacement is at most \(4s\omega/R'\) and \(s/R'\le1\) (which follows from \(s\le m\sin(\pi/8)\)). Implicit differentiation gives the rounded bound. Zero sets and labels elsewhere follow directly from the strict winner inequalities; no a priori graph or topological assumption is used.

For NC1–NC2 sequences, \(s\asymp\varepsilon\). The integral of the first component of \(q_s\) tends to zero by NC2, bounded convergence in measure and measurable approximants within \(\varepsilon^2\) of the optimal mismatch. The integral of the second tends to zero by NC1. The widths are all at least \(1/4\) except on a set of vanishing marginal measure by aligned Gaussian label convergence. The [near-one price estimate](THREE_CELL_NEAR_ONE_EFFECTIVE_LOCALIZATION.md#quantitative-directional-cut-convergence-and-prices)
makes the price term vanish for actual maximizers. For fixed \(L\) one can choose an error tolerance \(\omega_j\to0\) slowly enough to obtain these exact stationary collars about a radius set with complementary marginal measure \(o(1)\). Hence one obtains actual consecutive arcs and uniform slope control on the full \(Ls\)-neighborhood of every good radius. To obtain all radii by this route requires that every discarded interval have inradius at most \(Ls\) or an independent upgrade of the local charge on each longer interval. NC1–NC2 do not give that: the integrated bounds admit omission of radial lengths \(\ell_j\gg s_j\) with \(\ell_j\to0\).

## A common macroscopic gauge and the exceptional gaps

Fix \(I=[m,M]\subset(0,\infty)\) and work at \(s\le m/4\).
The joint radial density relative to \(dR\,dU\), on
\(R,U\in[m/2,2M]\) and \(|R-U|\le s\), is bounded below by \(c_I/s\)
for a constant \(c_I>0\). Its exact formula is
\[
  \frac{RU}{s^2}e^{-(R^2+U^2)/(2s^2)}
                       I_0(\rho RU/s^2).
\]
The lower bound follows by integrating the defining angular integral
on a window of width \(1/\sqrt\kappa\) at zero, using
\(\cos\theta\ge1-\theta^2/2\). The combined exponential is bounded
below on this region because its exponent is
\(-[(R-U)^2+2(1-\rho)RU]/(2s^2)\).
Use the same lower bound for the conditional radial law when \(R\in I\),
after division by the marginal density and adjustment of \(c_I\).

Smooth the slices only in the radial coordinate:
\[
 \widetilde F_R=\int_{-s}^s k_s(u) F_{R+u}\,du,\qquad
                   k_s(u)=s^{-1}(1-|u|/s)_+ .
\]
This is a Lipschitz path in \(L^1(\sigma_{\rm circ};\ell^1)\).
Writing \({\cal R}_\rho=\int D(R,U)dP_\rho(R,U)\), the zero integral
of the tent derivative and the preceding density bound give
\[
 \int_I\|\widetilde F'_R\|_1\,dR\le\frac{{\cal R}_\rho}{c_I s},
 \qquad
 \int_I\|\widetilde F_R-F_R\|_1\,dR\le\frac{{\cal R}_\rho}{c_I}.
\]
The integral of \(\|\widetilde F_R-T\|_1\) on \(I\) is at most
\(C_I\Delta\), by the positive lower bound for the ordinary radial
density on \([m/2,2M]\). Comparing any radius to the mean over \(I\)
therefore gives
\[
 \sup_{R\in I}\|\widetilde F_R-T\|_1
                 \le C_I(\Delta+{\cal R}_\rho/s).
\]
Pointwise at every good radius, the conditional lower bound also gives
\(\|\widetilde F_R-F_R\|_1\le C_I q_s(R)\): use
\(D(R,U)\le2\min(1,D(R,U)/s)\). Thus \(\|J_R-T\|_1\) is bounded
uniformly on the good radii by \(C_I(\Delta+{\cal R}_\rho/s+q_s(R))\).
Consecutive triples with all three widths bounded below and with
this mismatch tending to zero have the cyclic order of \(T\) and
each of their labeled endpoints tends to its assigned ray. This
follows by compactness of the centers and widths and by the
distinct cyclic order of the limiting labeled arcs.
The conclusion gives one macroscopic labeling and orientation on
all the good collars. Its uniform estimate concerns the
radially averaged slices. It does not bound the microscopic
displacement on discarded intervals.

A quantitative example of the latter limitation can even retain exact stationarity in a local Euclidean blow-up. Center a disk of radius \(s_j^{3/4}\) at a fixed point on one reference simplex ray, away from the origin. On the disk replace its adjacent two labels by the binary coloring \(\operatorname{sgn}\sin(\pi n\cdot(x-x_0)/s_j)\), leaving the third absent and the exterior unchanged. Reflection in the ray preserves the Gaussian density and exchanges the two labels, so the resulting ordinary partition remains exactly balanced. Its label mismatch is \(O(s_j^{3/2})\); since each changed pair touches the disk, its noise disagreement exceeds that of the simplex by at most \(O(s_j^{3/2})=o(s_j)\). In the noise coordinates the limit is the Euclidean binary periodic stripe. This stripe satisfies the exact Euclidean Gaussian winner condition with zero prices: convolution by the standard Gaussian is the heat evolution at time \(1/2\), and the odd reflections across the boundaries of each strip give Dirichlet heat evolution with a strictly positive initial value on the positive strip. The strong maximum principle preserves the sign in each open strip. On bounded local noise windows the Gaussian OU scores of the transplanted partition tend in every fixed derivative order to the stripe scores, by the Gaussian tail and \((1-\rho_j)|x_0|/s_j\to0\). Those partitions need not be Gaussian stationary or maximizing, and the Euclidean stripe is a saddle rather than a cut minimizer. Thus aggregate coherence and a pointwise limiting winner equation leave open the collar gaps. Compact replacement inequalities can detect configurations of this kind.

## Conditional propagation of binary slope through a collar gap

Let \(s=\sqrt{1-\rho^2}\), \(\rho\ge1/2\), and let \(A\) be a Gaussian stationary winner. After a fixed orthogonal choice of coordinates and labels, suppose there is a globally Lipschitz model graph \(t=h(x)\) with \(\|h\|_\infty\le B\), \(\|h'\|_\infty\le \Lambda\). Its upper and lower half-regions are given the corresponding two labels. Assume the actual labeling agrees with this binary model almost everywhere on the union of the balls
\[
 B_{Ls}\bigl(\rho(x,h(x))\bigr),\qquad x\in J=[a,b]\subset[-M,M],
\]
and the curve \((x,h(x))\) is a true adjusted tie for those two labels on \(J\). Finally assume \(|h'|\le\eta\) outside \(J\). The choice of graph outside the checked binary region is only auxiliary; it is allowed to be a Lipschitz extension making this last condition true.

There is an effective constant \(C=C(M,B,\Lambda)\) such that, writing \(\ell=b-a\),
\[
 \operatorname*{ess\,sup}_{x\in J}|h'(x)|
     \le \eta + C(1+\ell/s)^{5/2}\exp(-L^2/4).
\]
Thus protected binary graphs with two good endpoints allow polynomial propagation of slope through a radially long gap. The hypotheses do not supply a graph or exclude a spectator in that gap.

Use \(P_b(x,t)\) for the unpriced pair score of the binary graph. Gaussian conditioning gives
\[
 P_b(x,h(x))= 2\int_{\mathbb R}
    \Phi\big((\rho h(x)-h(y))/s\big)\phi_s(y-\rho x)\,dy-1.
\]
Changing variables \(y=\rho x+sz\), and differentiating the tie identity along the Lipschitz graph at almost every \(x\), gives
\[
 v(x)-\mathcal W_x v=F(x),\qquad v=h',
 \quad
 \mathcal W_xv=\frac{\int k(x,y)v(y)\,dy}{\int k(x,y)\,dy},\quad
 k(x,y)=\phi_s(y-\rho x)\phi\big((h(y)-\rho h(x))/s\big).
\]
The two first derivatives of the actual-minus-binary pair score at a center have absolute value at most \(2s^{-1}\exp(-L^2/4)\) by the Gaussian tail in dimension two, Cauchy–Schwarz and the unit variance of a linear Gaussian. The derivative of the constant price vanishes. The chain rule and the factor \(2\rho/s\) in the model derivative therefore give \(|F|\le C\exp(-L^2/4)\). In the denominator, \(\int k(x,y)dy\ge c(M,B,\Lambda)>0\) by integrating \(|x-y|\le s\). On that interval \(|y-\rho x|/s\le1+M\) and \(|h(y)-\rho h(x)|/s\le\Lambda+B\).

The detailed balance density is exactly \(a(x,y)=\phi_2(x,h(x)) k(x,y)=a(y,x)\); the common positive constant suppressed in this equality is independent of \(x,y\). This follows by expanding the two squared differences in the Mehler density. On \([a-s,b+s]^2\) with \(|x-y|\le s\) it is at least \(c(M,B,\Lambda)/s\). Also \(\lambda(x)=\int a(x,y)dy\) is bounded above everywhere and below on \(J\) by positive such constants, and \(\sup_y k(x,y)\le C/s\).

For \(u=(v-\eta)_+\), zero outside \(J\), the symmetric form
\[
 \mathcal E(u,u)=\frac12\iint a(x,y)(u(x)-u(y))^2\,dx\,dy
\]
is bounded above by \(\int_J u(x)\lambda(x)F(x)\,dx\), using \((u(x)-u(y))(v(x)-v(y))\ge (u(x)-u(y))^2\). To give the elementary pinned Poincaré step, cover \(J\) by at most \(N=\lceil 2\ell/s\rceil\) intervals of length \(s/2\), starting at \(a\), and append the unchanged interval on the left. The residual variation within each interval is its within-interval squared difference integral divided by twice its length. The sum of squared interval means is controlled by \(N^2\) times the sum of neighboring squared mean differences by the telescoping path to the left exterior anchor. Jensen bounds each latter term by the neighboring-rectangle integral divided by the squared interval length. All the compared distances are at most \(s\) and the rectangles are disjoint. With the local lower bound for \(a\), this proves
\(\|u\|_2^2\le C(1+\ell/s)^2\mathcal E(u,u)\).
The energy inequality and Cauchy–Schwarz imply
\[
 \|u\|_2\le C(1+\ell/s)^2\sqrt{\ell}\sup_J |F|.
\]
Finally truncation of the averaging equation gives \(u(x)\le |F(x)|+\mathcal W_xu\), and the normalized positive kernel has supremum \(C/s\), integral one and \(L^2\) norm at most \(\sqrt{C/s}\). This yields the claimed supremum bound. Apply the same proof to \(-v\) for the other sign.

With globally exact binary data \(F=0\) the argument gives preservation of the exterior slope interval without an error. For two endpoint collars the imperfect-model error becomes small with buffer \(Ls\) as long as \(L\) is a sufficiently large multiple of \(\sqrt{\log(2+\ell/s)}\). This proof controls the angular or tangential clock after the hard topological question of a single coarsely fitted binary graph has been resolved.
