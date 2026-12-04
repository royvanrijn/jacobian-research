# Adaptive Gaussian reveals still require endpoint consistency

Fix \(0<\rho<1\). Let \(B\) be standard planar Brownian motion. Two
Gaussian endpoints are generated as
\[
 X=B_\rho+\sqrt{1-\rho}\,Z,\qquad
 Y=B_\rho+\sqrt{1-\rho}\,Z',
\]
with independent standard Gaussians \(Z,Z'\) independent of \(B\).
Use the Brownian filtration, optionally enlarged at time zero with
independent randomization. Let \(\tau\le\rho\) be any stopping time.
Its stopped history is \(\mathcal H=\mathcal F_\tau\).

1. For a fixed ordinary partition \(A\), put
   \(A^\tau=(A-B_\tau)/\sqrt{1-\tau}\) and
   \(r_\tau=(\rho-\tau)/(1-\tau)\). Then
   \[
        S_\rho(A)=\mathbb E S_{r_\tau}(A^\tau).                 \tag{SR1}
   \]
2. Let \(T\) be the centered tripod, \(p^\tau\) the masses of
   \(T^\tau\), and \(V_r(p)\) the maximal stability at masses \(p\)
   over planar partitions. If \(\mathbb P(0<\tau<\rho)>0\), then
   \[
         \mathbb E V_{r_\tau}(p^\tau)>S_\rho(T).                \tag{SR2}
   \]
   More precisely, for \(0<\delta<\rho/2\) and \(p_0>0\),
   the gap in (SR2) has a positive explicit lower bound depending
   only on \(\delta,\rho,p_0\) whenever
   \(\mathbb P(\delta\le\tau\le\rho-\delta)\ge p_0\).
3. Suppose a history-dependent ordinary rule \(L(\mathcal H,X)\)
   has the exact conditional masses \(p^\tau\). If
   \(\mathbb P(\tau>0)>0\), then zero conditional variance of
   \(L(\mathcal H,X)\) given \(X\) forces the endpoint rule to be
   exactly \(T\), up to null sets. The corresponding approximate
   statement is uniform over stopping rules that have probability
   at least \(p_0>0\) of revealing through time \(\delta>0\).

These statements apply also in higher dimension for a cylindrical
tripod. The nonattainment witness and the annulus argument then use
the active two-dimensional projection. The stopped-history
injectivity argument uses the full dimension.

## Stopped identity and uniform annulus

By the strong Markov property, conditional on \(\mathcal H\) the
common future Gaussian increment has covariance
\((\rho-\tau)I\). It is followed by the two independent increments
of covariance \((1-\rho)I\). In particular the standardized
conditional pair has correlation \(r_\tau\). This yields (SR1).

For explicit annulus constants suppose \(0<p_0\le1\) and set
\[
 b_0=\sqrt{p_0\delta/4},\qquad
 R=\sqrt{16\rho/p_0},\qquad
 a=R(b_0/R)^{8/p_0}.
\]
The probabilities that \(|B_\delta|<b_0\) or
\(\sup_{0\le t\le\rho}|B_t|\ge R\) are each at most \(p_0/8\).
The former uses the exact planar Gaussian radial law and the
latter uses the maximum inequality for \(|B_t|^2\).
A planar Brownian motion starting at \(b_0\le |x|<R\) hits
radius \(a\) before radius \(R\) with probability
\[
            \frac{\log(R/|x|)}{\log(R/a)}\le p_0/8.
\]
The displayed formula follows by stopping the harmonic function
\(\log|x|\) on the annulus. Consequently
\[
 \mathbb P\bigl(\delta\le\tau\le\rho-\delta,\ a\le|B_\tau|\le R\bigr)
                  \ge 5p_0/8.                                \tag{SR3}
\]
The same calculation applies to any full-filtration stopping
time in higher dimension, because the good event controls the
active planar path at all times in the window. An arbitrary
interior stopping event of positive probability has a positive
probability subevent in some fixed window of this form.

## Explicit improvement of a translated tripod

Here is a planar proof of the required conditional gap with
constants. Let \(Y_z=T+z\) with \(a\le |z|\le Z_0\), and let
\(r_-\le r\le r_+\), with \(0<r_-\le r_+<1\).
Write \(\sigma=\sqrt{1-r^2}\) and
\(\sigma_*=\sqrt{1-r_+^2}\). Choose an edge with signed unit
normal \(n\) and outward unit tangent \(v\) such that
\(|z\cdot n|\ge |z|/\sqrt2\); the three normal outer products sum
to \(3I/2\). Orient \(n\) from cell \(j\) to cell \(i\).
Relative to the apex in \((v,n)\) coordinates, cell \(i\)
occupies \(n'>0,\ v'\ge -n'/\sqrt3\), and cell \(j\) occupies
\(n'<0,\ v'\ge n'/\sqrt3\).

For the pair score \(U=T_r(1_{Y_{z,i}}-1_{Y_{z,j}})\) on that edge,
normal integration gives
\[
 U(z+s v)=\int_0^\infty
 [\phi(u-\eta)-\phi(u+\eta)]\,\Phi(\chi+u/\sqrt3)\,du,
 \quad
 \eta=-\frac{(1-r)z\cdot n}{\sigma},\quad
 \chi=\frac{rs-(1-r)z\cdot v}{\sigma}.
\]
Differentiate in \(s\). The derivative has the sign of \(\eta\).
On \(1\le s,u\le2\),
\[
 \begin{split}
 |\phi(u-\eta)-\phi(u+\eta)|
 &\ge 2\phi(0)e^{-(4+\eta_*^2)/2}\,\eta_-,\\
 \phi(\chi+u/\sqrt3)&\ge\phi(0)e^{-\chi_*^2/2},
 \end{split}
\]
where \(\eta_*=Z_0/\sigma_*\),
\(\eta_-=(1-r_+)a/\sqrt2\), and
\(\chi_*=(2+Z_0)/\sigma_*+2/\sqrt3\).
The first line uses \(|\sinh(u\eta)|\ge u|\eta|\).
Thus the absolute score gap between \(s=1\) and \(s=2\) is at
least
\[
 D=2r_- \phi(0)^2\eta_-
                   \exp[-(4+\eta_*^2+\chi_*^2)/2].
\]
The score \(U\) is \(1/\sigma_*\)-Lipschitz. In a unit
direction this follows by differentiating the Gaussian
conditional law and using \(|1_i-1_j|\le1\), yielding the bound
\(r\mathbb E|N(0,1)|/\sigma\).

Take \(d=\min(1/4,D\sigma_*/8)\). At the lower-score edge point
place a disk of radius \(d/2\) with center shifted by \(dn\);
at the higher-score edge point use center shifted by \(-dn\).
They lie inside cells \(i\) and \(j\) respectively, since their
relative tangential coordinate is positive and the normal
coordinate has the required sign. Both disks have Gaussian
mass at least
\[
                  m_*=\frac{d^2}{8}e^{-(Z_0+3)^2/2}.
\]
The pair score increases by at least \(D/2\) from any point of
the first disk to any point of the second. Exchange equal
masses \(m_*\) between the disks. The linear part of the exact
stability change is at least \(m_*D\), and the quadratic part
is nonnegative by positivity of \(T_r\). In particular
\[
       V_r(\gamma(Y_z))-S_r(Y_z)\ge m_*D .                      \tag{SR4}
\]
This is a quantitative local instance of the shifted-flat
obstruction of [Heilman–Mossel–Neeman, Theorem 2.6](https://arxiv.org/abs/1403.0885).

On the event in (SR3), \(T^\tau\) is a translated tripod with
\[
  Z_0=R/\sqrt{1-\rho+\delta},\qquad
  r_-=\delta/(1-\rho+\delta),\qquad
  r_+=(\rho-\delta)/(1-\delta).
\]
Its apex has length at least \(a\). Hence (SR2) has a gap of
at least \((5p_0/8)m_* D\). Off this event \(T^\tau\) is feasible
for the conditional optimization. The expected optimum here is
measurable: \(V_r(p)\) is continuous jointly in \(r<1,p\),
using the [conditional mass repair](GAUSSIAN_POSTERIOR_PARTITION_COMPATIBILITY.md#the-conditional-comparison) and the uniform operator continuity
of \(T_r\) on compact correlation intervals. The explicit two-disk
swap itself is also a measurable conditional family: choose the
first edge achieving the largest absolute displacement, compare
the two scores at the designated points, and take an equal mass
from each disk using Gaussian coordinate ranks. The stopped
history can therefore attain a strictly better adaptive value
even under exact conditional masses. At an endpoint stopping
time (\(\tau\in\{0,\rho\}\) almost surely), no interior
conditional comparison is made: the residual problem is the
original problem or the independent one.

## Compatibility and an adaptive observability estimate

Represent the history-dependent label by a standard coordinate
vector \(L=L(\mathcal H,X)\). Set
\[
 F(X)=\mathbb E[L\mid X],\qquad
 \mathcal E=\mathbb E|L-F(X)|^2,\qquad f^T=(1_{T_i})_i.
\]
If \(\mathcal E=0\) the labels are a deterministic function of
the endpoint. More quantitatively, equality of conditional
masses gives
\[
 \mathbb E\big|\mathbb E[F(X)-f^T(X)\mid\mathcal F_\tau]\big|^2
                         \le\mathcal E.                        \tag{SR5}
\]
This uses conditional Jensen and
\(\mathbb E[L-f^T(X)\mid\mathcal F_\tau]=0\).
The estimate \(|S^{\rm ad}-S_\rho(F)|\le2\mathcal E\) continues
to hold: expand the difference and use the conditional
expectation of \(|L-F(X)|_1/2\), which is \(1-|F(X)|^2\).
The joint law is symmetric under exchange of \(X,Y\).

For a general endpoint function \(e\in L^2(\gamma;\mathbb R^3)\)
write \(M_t=\mathbb E[e(X)\mid\mathcal F_t]\) for \(0\le t\le\rho\).
The event \(\{\tau\ge t\}\) belongs to both
\(\mathcal F_t\) and \(\mathcal F_\tau\). Optional sampling at
\(t,\tau\vee t\), followed by conditional Jensen, gives
\[
 \mathbb E|M_\tau|^2
       \ge\mathbb E[1_{\{\tau\ge t\}}|M_t|^2].                  \tag{SR6}
\]
For \(t>0\), \(M_t=T_{\sqrt t} e(B_t/\sqrt t)\).
This is a real analytic function of the argument: the Gaussian
integral extends analytically locally using Cauchy–Schwarz
against the \(L^2(\gamma)\) norm. If it vanishes on an event of
positive Brownian probability, its analytic zero set has
positive Lebesgue measure, so it vanishes identically.
Injectivity of \(T_{\sqrt t}\) gives \(e=0\).
Whenever \(\mathbb P(\tau>0)>0\), some \(t>0\) has
\(\mathbb P(\tau\ge t)>0\). Applying (SR6) and (SR5) proves the
zero-defect claim.

There is also a uniform, qualitative modulus for
\(\mathbb P(\tau\ge t)\ge p_0>0\) at a fixed \(t>0\).
On the \(L^2(\gamma)\) ball \(\|e\|_2\le\sqrt2\), the implication
\[
 \mathbb E|M_\tau|^2\to0
              \quad\Longrightarrow\quad
 \|T_{\sqrt\rho}e\|_2\to0                                    \tag{SR7}
\]
holds uniformly over all such stopping rules. Otherwise,
extract a weak limit \(e_\infty\) of a violating sequence of
\(e\)'s. Compactness of \(T_{\sqrt t}\) gives strong \(L^2\)
convergence of the deterministic-time scores. For any
\(\varepsilon>0\), (SR6) and Chebyshev show that
\(\gamma\{|T_{\sqrt t}e_\infty|\le\varepsilon\}\ge p_0\):
the lower bound follows by restricting to the survival event
and deleting events where either the deterministic-time score
or its difference from the limit exceeds \(\varepsilon/2\).
The events may vary with the stopping rule and need not be
sets determined by \(B_t\); the limit score always has the
same Gaussian marginal. Decrease \(\varepsilon\) to zero
and use analyticity and injectivity as above. Finally compactness
of \(T_{\sqrt\rho}\) gives the desired contradiction. Applied
to \(F-f^T\), this implies
\[
 |S^{\rm ad}-S_\rho(T)|
 \le 2\mathcal E+2\|T_{\sqrt\rho}(F-f^T)\|_2=o(1)
\]
uniformly as \(\mathcal E\to0\). In particular any family
realizing a uniform positive stopped-reveal gain must have a
positive incompatibility cost.

This rules out a sharp conditional bound based only on the
exact conditional masses at an interior stopping time.
A treatment of adaptive reveals that retains constraints
across histories remains a separate problem.

## State-dependent edits of a common endpoint rule

The failure of conditional stationarity extends beyond shifted tripods at
deterministic reveal times. Suppose \(A\) is an ordinary planar
three-label partition with a regular open \(i,j\) interface arc, and
suppose its effective dimension is two. Fix \(0<t<\rho\) and let
\(r=(\rho-t)/(1-t)\), \(\varsigma^2=(1-t)(1-r^2)\).
Conditional on reveal location \(z\), the physical-space pair score of
these labels at an interface point \(x\) is
\[
  \bigl(G_{\varsigma}*(1_{A_i}-1_{A_j})\bigr)(rx+(1-r)z),
\]
where \(G_{\varsigma}\) has covariance \(\varsigma^2 I\).
For two fixed points \(x_1,x_2\) of the open arc, write \(D(z)\)
for the difference of these scores. If \(D(z)\ne0\), exchanging
equal small conditional Gaussian masses near the two points in
the appropriate directions raises conditional stability. The
positive linear gain follows by continuity of the scores and
the two incident labels' local open sides. The quadratic gain
is nonnegative.

For some \(x_1,x_2\) on the arc, \(D\) is a nonzero analytic function.
Otherwise all the vectors \(r(x_1-x_2)\) are periods of the smoothed
contrast, because \((1-r)z\) runs through the plane. Fix a regular
point \(x_1\) and let \(x_2\) tend to it along the arc. Integer
multiples of the resulting small periods converge to every vector
in the tangent line. Continuity gives invariance of the smoothed
contrast along that line. Gaussian convolution is injective on
bounded functions, so the unsmoothed contrast has the same
invariance. For three ordinary labels its three possible values
\(1,-1,0\) specify the entire partition. This contradicts effective
dimension two.

The exceptional zero set of \(D\) has Lebesgue measure zero.
Thus the conditional partition is locally improvable at its own
masses for almost every reveal location at each fixed interior
time. This applies to actual planar maximizers with regular arcs as
well as to the tripod. It also applies on the interior part of a
countably valued stopping clock, since the law of \(B_t\) restricted
to \(\{\tau=t\}\) is dominated by its Gaussian marginal. A general
adaptive stopping time can in principle select an exceptional set
and this argument by itself does not control that situation for an
arbitrary partition.

There is a separate constraint on turning a selective branch edit
into a new ordinary endpoint rule. Let \(f\) be any ordinary
endpoint rule and let \(\mathcal U\in\mathcal F_\tau\) have positive
probability. Suppose the adaptive rule agrees with \(f(X)\) on
\(\mathcal U\). With \(q(x)=\mathbb P(L\ne f(X)\mid X=x)\), one has
\[
 \mathcal E
 \ge 2\mathbb E[q(X)(1-q(X))]
 \ge 2\mathbb E[q(X)\mathbb P(\mathcal U\mid X)].                \tag{SR8}
\]
The first inequality follows by conditioning on \(X\) and expanding
the sum of squares of the three conditional label probabilities.
The conditional density of \(X\) given any stopped history is an
everywhere-positive Gaussian. Hence \(\mathbb P(\mathcal U\mid X)\)
is almost surely positive. An edit that leaves any positive-measure
branch alone and is an ordinary deterministic endpoint rule must
therefore leave all branches alone. This assertion imposes no
conditional mass requirement.

One can bound the cost in (SR8) on any bounded endpoint window.
For \(d\)-dimensional Brownian endpoints, if
\(\mathbb P(\mathcal U)\ge p_0>0\), choose \(R_0>0\) with
\(R_0^2=2d\rho/p_0\). The maximal inequality for \(|B_t|^2\)
gives \(\mathbb P(\mathcal U,\ |B_\tau|\le R_0)\ge p_0/2\).
A Gaussian conditional density lower bound then yields
\[
 |x|\le M\quad\Longrightarrow\quad
 \mathbb P(\mathcal U\mid X=x)\ge
 \frac{p_0}{2}\exp[-(M+R_0)^2/(2(1-\rho))].
\]
In fact the ratio of the density \(N(B_\tau,(1-\tau)I)\) to the
standard Gaussian density on this event and window is at least the
exponential in this display; the variance prefactor is at least
one. Exact conditional masses, when imposed, additionally force
the original endpoint rule by (SR5)–(SR6), whether or not a branch
is left alone.

For a stopping time \(\tau\) supported close to the right endpoint \(\rho\),
the optimized conditional gap is bounded above by
\((\rho-\tau)/(1-\tau)\) pointwise. Indeed for any partition of
masses \(p\),
\(\|p\|^2\le S_{r_\tau}\le\|p\|^2+r_\tau(1-\|p\|^2)\), by the
nonnegative Hermite spectrum. Thus a vanishing residual
correlation can make the bound arbitrarily close to \(S_\rho(T)\).
It gives no independent estimate of the stopped posterior
second moment, which at \(\tau=\rho\) is \(S_\rho(T)\) exactly.
At the other endpoint, as a deterministic time \(t\) tends to zero,
the optimized gap tends to
\(V_\rho(1/3,1/3,1/3)-S_\rho(T)\) by continuity. The same holds for
clocks with \(\tau\to0\) in probability, since \(B_\tau\to0\) in
probability by Brownian continuity and the integrands are bounded.

## Endpoint projection reverses the order of adaptive quadratic costs

An alternate way to enforce compatibility is to average the history
out of each adaptive label, conditional on its endpoint. This operation
has no uniform multiplicative comparison between adaptive and endpoint
noise energies, even for perturbations with exact zero mean in every
history.

For a fixed \(0<t<\rho<1\), let \(U,W,W'\) be scalar standard
Gaussians with \(U\) independent of the pair and \((W,W')\) of
correlation \(r=(\rho-t)/(1-t)\). Let
\(X=\sqrt t\,U+\sqrt{1-t}\,W\), \(Y=\sqrt t\,U+\sqrt{1-t}\,W'\).
For \(\mathbb E[h(U,W)\mid U]=0\), compare
\[
 F_h(x)=\mathbb E[h(U,W)\mid X=x],\qquad
 K(h)=\mathbb E[h(U,W)h(U,W')],\qquad
 E(h)=\mathbb E[F_h(X)F_h(Y)].
\]
Write \(H_j\) for the normalized scalar Hermites. On the homogeneous
degree \(n\) block with zero conditional mean,
\[
 h(U,W)=\sum_{j=0}^{n-1} c_j H_j(U)H_{n-j}(W).
\]
The Mehler eigenvalues give \(K(h)=\sum_{j<n}r^{n-j}c_j^2\).
Expansion of \(H_n(\sqrt t\,U+\sqrt{1-t}\,W)\) in independent
Gaussian coordinates gives
\[
 E(h)=\rho^n\left(\sum_{j<n}c_j
      \sqrt{\binom nj}\,t^{j/2}(1-t)^{(n-j)/2}\right)^2.
\]
Therefore the exact optimal ratio on this block is
\[
 \sup_{h\ne0}\frac{E(h)}{K(h)}
   =\rho^n\left[\left(t+\frac{1-t}{r}\right)^n-t^n\right].      \tag{SR9}
\]
This follows by weighted Cauchy–Schwarz with equality when \(c_j\)
is proportional to
\(\sqrt{\binom nj}\,t^{j/2}(1-t)^{(n-j)/2} r^{-(n-j)}\).
For \(n\ge2\) the opposite ratio is unbounded on the same block,
since the projection coefficient has a nonzero kernel and the
adaptive energy is positive definite on the block. The expression
in (SR9) tends to infinity with degree because
\[
                 \rho\left(t+\frac{1-t}{r}\right)
                 =1+\frac{t(1-\rho)^2}{\rho-t}>1 .
\]
Thus both order reversals are possible at every fixed interior
deterministic reveal time. For example, at \(\rho=3/4\) and
\(t=3/8\) formula (SR9) gives exactly \(25/32\) at degree one
and \(1075/1024\) at degree two. For example, at \(\rho=3/4\) and
\(t=3/8\), the residual correlation is \(3/5\). The exact ratio
on degree one is \(25/32\) and the optimal degree-two ratio is
\(1075/1024\).

The reversals hold for bounded simplex-valued assignments with
conditional masses exactly \((1/3,1/3,1/3)\). First truncate \(h\)
and subtract its conditional mean given \(U\); this preserves
boundedness and converges strongly in \(L^2\). Both quadratic
functionals are continuous in that norm. Then use
\((1/3,1/3,1/3)+\varepsilon h(1,-1,0)\), with a positive
\(\varepsilon\) small enough to stay in the simplex. The two
stabilities are \(1/3+2\varepsilon^2 K(h)\) and
\(1/3+2\varepsilon^2 E(h)\). Ratios of the energies above \(1/3\)
can consequently be made arbitrarily large or arbitrarily small.

They also arise as limits of ordinary adaptive labels with
the same conditional masses. Refine a nested sequence of finite
quantile partitions of \(W\). For each \(U\), replace the
fractional assignments inside each quantile interval by three
consecutive ordinary assignments with the same conditional
interval masses. The construction is jointly measurable and
preserves the masses given \(U\) exactly. If \(P_N\) is the
one-variable projection onto the quantile partition, the
replacement error lies in the range of \(I-P_N\) on each fiber.
The compactness of \(T_{\sqrt r}\) implies that
\(\|T_{\sqrt r}(I-P_N)\|_{\rm op}\to0\), which gives convergence
of the adaptive energies, uniformly over bounded errors of this
type. To handle the projected endpoint energies, test against
an arbitrary \(\psi(X)\in L^2\). The conditional-interval
orthogonality of the replacement error annihilates its pairing
with the \(W\)-panel projection of
\(\psi(\sqrt t\,U+\sqrt{1-t}\,W)\). These projections converge
strongly in \(L^2(U,W)\), so the projected assignments converge
weakly in \(L^2(X)\). Compactness of \(T_{\sqrt\rho}\) gives
convergence of their endpoint energies.

The comparison here concerns energies above the constant
label-mass contribution. The difference of agreement probabilities still obeys the additive
compatibility estimate following (SR5). The obstruction applies to
multiplicative energy comparisons and monotone projection for
common-history perturbations.
