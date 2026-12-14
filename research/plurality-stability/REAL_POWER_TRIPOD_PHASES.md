# A continuous exponent through Plurality Is Stablest

## 1. What changes when the exponent varies?

Let $T$ be the regular tripod. For a balanced Gaussian triple $A$ in $\mathbb R^d$, $d\ge2$, put
$$
 s=\sqrt\rho,\quad \sigma=\sqrt{1-\rho},\quad
 T_s f(x)=\mathbb E f(sx+\sigma Z),\qquad
 M_{q,\rho}(A)=\sum_i\int (T_s1_{A_i})^q\,d\gamma ,
$$
where $Z$ is standard Gaussian, $0<\rho<1$ and $q>1$ is real. At $q=2$ this is ordinary Gaussian noise stability at correlation $\rho$. At integer $q$ it is the probability of unanimity across $q$ equicorrelated observations. Between integers it is a moment of conditional probabilities. Balance means that each mass is $p=1/3$. Uniqueness allows rotations, reflection, permutations, extra coordinates and changes on null sets.

The following results separate a local obstruction from a change of global winner.

* **An explicit interval of local stability.** For
$$
                        1.9998\le q\le 2.07                         \tag{1}
$$
and every $0<\rho<1$, the balanced second variation at the tripod has a strict gap modulo rotations, independent of dimension at fixed parameters. In the plane the tripod is a strict local maximum even among measurable competitors. The neighborhood is uniform on compact positive correlation bands below one. Thus on such bands a competing global winner in (1) must stay a positive distance away after reducing to the plane.
* **A global result near two.** There exist $\delta,\epsilon>0$ such that the tripod is the unique maximizer for $|q-2|<\delta$ and $0<\rho\le0.92+\epsilon$. The width in this assertion is existential. More generally, compact correlation sets in $(0,1)$ with unique global tripod optimality at two have open neighborhoods of the same optimality in both parameters.
* **A single crossing in the exponent at small correlation.** For every sufficiently small $\rho>0$ there is exactly one boundary $q_c(\rho)$ of tripod optimality on the entire half-line $1<q<\infty$. Below it the tripod wins uniquely, at it the tripod and the curved branch coexist, and above it the tripod loses strictly. With $x=\sqrt{2c_*/(9\rho)}$,
$$
 q_c(\rho)=x+\frac{\lambda_*}{2c_*}
 +\frac1x\left(\frac{\mu_*}{2c_*}-\frac{3\lambda_*^2}{8c_*^2}\right)
 +o(x^{-1}).                                                    \tag{2}
$$
Here $c_*,\lambda_*,\mu_*$ are the [finite-sample switch coefficients](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md). The curved winner is unique just above the crossing. The result excludes a return of the tripod at arbitrarily large exponents without classifying every later winner.
* **Loss of local stability near perfect correlation.** For each $\epsilon>0$ and all $\rho$ sufficiently close to one, the tripod fails even to be locally maximal whenever $q\ge(1-\rho)^{-9/2-\epsilon}$. This is a sufficient condition for instability, with no assertion of a sharp exponent.

These are internal proofs. The global range through $.92$ and the switch coefficients use earlier computer-assisted results. None of the assertions excludes a distant competitor at $q=2$ throughout the remaining global PIS interval.

### Comparisons and inputs

[Eldan, Theorem 1](https://arxiv.org/abs/1307.2781) treats every real $q>1$ for a single prescribed-mass set. Three disjoint halfspaces cannot realize the three separate optima. [Heilman and Tarter, Theorems 1.9 and 1.10](https://arxiv.org/pdf/2011.05583) give dimension reduction and small-correlation three-label optimality for the quadratic problem. We use the [quadratic interface analysis](SIMPLEX_INTERFACE_SYMMETRY.md), especially (S14)–(S18) and (S30)–(S38), and the [measurable comparison](POSITIVE_CORRELATION_CONTINUATION.md), (B2)–(B14). The proof of (1) compares the quadratic kernels only on the two rays of a common cell. The corresponding comparison on arbitrary pairs of points in the plane would fail for powers below two.

## 2. Dimension reduction for real powers

For any finite number of cells of prescribed positive masses, a maximum exists in each finite dimension, and every maximizer depends only on the span of its first moments. In particular three cells require at most a plane.

Use the [weighted translation proof](THREE_LABEL_GAUSSIAN_PHASE_TRANSITION.md), Section 7, with $q$ in place of $m$. For clarity we check the potential singularity when $q<2$. With fractions $f_i$, put $P_i=T_s f_i$. Weak compactness, strong convergence after smoothing and strict convexity on the fixed-mass class give ordinary maximizers. The scores divided by $q$ are $H_i=T_s(P_i^{q-1})$. For a unit direction $v$ write $D=\partial_v$. Differentiating the kernel and applying Cauchy–Schwarz gives
$$
 |D P_i|\le(s/\sigma)\sqrt{P_i},\qquad |D^2P_i|\le C_s .
$$
Thus $P_i^{q-2}(D P_i)^2$ is bounded, and $P_i>0$ everywhere. This justifies twice differentiating the shifted powers. For the distributional identity in the translation proof one can first use $T_s((P_i+a)^{q-1})$ in the pairing with $D f_i$ against the derivative of the score. Its first two spatial derivatives converge uniformly to those of $H_i$ as $a\downarrow0$, by smoothing. On the other side the terms $(P_i+a)^{q-2}(D P_i)^2$ converge by domination. This use of regularization concerns only the pairing, leaving the winner condition at the true scores unchanged.

For $v$ perpendicular to all first moments the same volume repair by small transfers at ties gives a nonpositive second derivative for the price-adjusted objective on translation. By the bulk identity it equals
$$
 q(q-1)(s^{-2}-1)\sum_i\int P_i^{q-2}(D P_i)^2\,d\gamma .
$$
Hence $D P_i=0$. Injectivity of $T_s$ and its translation formula give invariance in direction $v$. This proves the reduction.

## 3. Comparing weighted facet kernels

In the plane use cyclically oriented edges $(12),(23),(31)$ and Gaussian ray measure $d\nu(r)=\varphi(0)\varphi(r)\,dr$, $r>0$, with $\varphi$ the standard normal density. Put $P_i=T_s1_{T_i}$ and $\theta=q-2$. Denote the Mehler density relative to Gaussian measure by $K_s$. For two points on the boundary rays of the same cell $i$ define
$$
 K^{(i)}(x,y)=\int K_s(x,z) K_s(y,z) P_i(z)^\theta\,d\gamma(z).
$$
Write $D_q(r,t)$ for the same-ray kernel and $C_q(r,t)$ for the different-ray kernel. The scalar interactions for the equal-component and sum-zero edge sectors respectively are
$$
 K_-=2(D_q-C_q),\qquad K_+=2D_q+C_q,\qquad
 R_q(r)=\int K_+(r,t)\,d\nu(t).
$$
These follow by expanding the signed cell fluxes, giving diagonal entries $2D_q$ and off-diagonal entries $-C_q$. The equal-component sector is automatically balanced. Each sum-zero scalar component must have zero $\nu$-mean.

For (1) the two kernels obey
$$
 \gamma_q K_2^{(i)}\le K^{(i)}\le \Gamma_q K_2^{(i)},\qquad
 (\gamma_q,\Gamma_q)=
 \begin{cases}
 (1,1.001),&q<2,\\
 (0.89,1),&q\ge2 .
 \end{cases}                                                     \tag{3}
$$
Here $K_2^{(i)}=K_\rho(x,y)$ denotes the unweighted product integral. Indeed the conditional law of $z$ under that product is Gaussian with mean $s(x+y)/(1+\rho)$ and covariance $\sigma^2 I/(1+\rho)$ by completing the square. In $P_i(z)$ the displacement $sz/\sigma$ is therefore a vector in $T_i$ plus $\alpha Z$, $\alpha^2=\rho/(1+\rho)\le1/2$. Adding a vector of the cone preserves membership. For any $w$,
$$
 \Pr(Z+w\in T_i)\ge p\exp(w\cdot b_i/p-|w|^2/2),\qquad b_i=\int_{T_i}x\,d\gamma ,
 \tag{4}
$$
by Jensen on the shifted density. For $\theta\ge0$, Jensen on the logarithm now gives a ratio at least $\exp(-\theta(\log 3+1/2))>0.89$. For $\theta=-a<0$, the right side of (4) is at least $\exp(-2-|w|^2)$ since $|b_i|^2=3/(8\pi)$ and $\log 3+|b_i|^2/(2p^2)<2$. The upper ratio is at most $e^{2a}/(1-a)<1.001$. All decimal inequalities here follow, for example, from $\log3<1.10$, $3.14<\pi<22/7$, $e^x\le(1-x)^{-1}$ for $0\le x<1$ and the cubic Taylor lower bound for $e^{-0.112}$.

The negative second variation divided by $q(q-1)$ in either scalar sector is
$$
 \mathcal Q_\pm(h)=\rho\int R_q h^2\,d\nu-\iint K_\pm(r,t)h(r)h(t)\,d\nu(r)d\nu(t).
 \tag{5}
$$
To verify the local coefficient, use the cell scores $H_i/(q-1)$. Their contrast vanishes on the interface by reflection. Its derivative in the inward normal is obtained by differentiating twice through the two smoothings, one derivative commutation contributing $s$ at each step. The result is the weighted interaction on the inward boundary normals, projected onto the given normal. The shared edge contributes $2D_q$ and the two other edges contribute $C_q/2$ each since the inward normals of the same sector have dot product $1/2$. Thus the derivative is $\rho R_q$. For $\theta<0$ regularize as in Section 2, using (3) for domination on the rays. The thin-strip expansion as in (B6) gives (5) for smooth compactly supported motions away from the vertex. Section 4 justifies the weighted expansion for general measurable comparisons as well. The bounded forms extend to the balanced $L^2$ space. The local coefficient is for the unnormalized interaction in (5), which is $\rho$ times the normalization of (S37) at two. The second row identity is
$$
 \int K_-(r,t)t\,d\nu(t)=\rho R_q(r)r .
 \tag{6}
$$
Indeed rotate the partition infinitesimally. The outward speeds on the cyclic rays are all $t$ up to a common sign. Differentiating the score tie at the rotated point gives (6) by equivariance. Equivalently, commute the rotation generator through each smoothing and take the signed ray flux. The weighted integrals with the extra factor $t$ converge by (3). For differentiation under smoothing, $|\nabla P_i|\le C\sqrt{P_i}$ bounds the derivative of $P_i^{q-1}$ by a constant times the rotation radius throughout (1).

### Equal-component speeds

The kernel $K_-$ is strictly positive for $r,t>0$. Reflect the two rays of cell $i$ into each other about its bisector. Twice the difference of the two product integrals is the integral of the product of the two reflected kernel differences with weight $P_i^\theta$. These differences have the same strict sign off the bisector. Thus (6) writes (5) as
$$
 \frac12\iint K_-(r,t)rt\left(\frac{h(r)}r-\frac{h(t)}t\right)^2\,d\nu(r)d\nu(t).
$$
The only null direction is $h(r)=br$. There is a gap on its orthogonal complement. Indeed (3) and (S15) bound $R_q$ above and away from zero at fixed $\rho$, and the integral operator is compact by Gaussian square integrability as in (B6)–(B8). Normalizing by the positive multiplication operator reduces the assertion to isolation of a simple nonzero eigenvalue of a compact self-adjoint operator.

### Sum-zero speeds

Write $\Sigma=\sqrt{1-\rho^2}$ and $\ell=3\varphi(0)/2$. For $\rho\ge1/2$ use the exact row subtraction
$$
 \mathcal Q_+(h)=\tfrac12\iint K_+(h(r)-h(t))^2\,d\nu d\nu
                   -(1-\rho)\int R_q h^2\,d\nu .
$$
By (3), the even reflected OU bound (S31)–(S32) and $R_2\le2\varphi(0)/\Sigma$, this is at least
$$
 \frac{\varphi(0)(1-\rho)}{\Sigma}
 \left(\tfrac32\gamma_q(1+\rho)-2\Gamma_q\right)\|h\|_2^2>0
$$
for nonzero mean-zero $h$. Keeping the factor $1-\rho$ in the negative term is essential.

For $\rho\le1/2$ the unweighted interaction on the balanced sum-zero sector is at most $\rho\ell\sqrt3/2$ times the squared norm by (S35). Also $R_2\ge\ell/\Sigma$. For $q\ge2$ the interaction can only decrease **as a quadratic form**, by its representation as the sum of $\int P_i^\theta |T_s\lambda_i|^2\,d\gamma$ over signed incident flux measures $\lambda_i$. Here $T_s\lambda(z)=\int K_s(x,z)d\lambda(x)$. Since $0.89>\sqrt3/2$, (5) is positive with a gap.

For $q<2$ let $a=2-q\le1/5000$. By (4) and $s/\sigma\le1$, $P_i(z)^{-a}-1\le e^{a(2+|z|^2)}-1$. Put $r_0=3/4$, $u=\rho/r_0\le2/3$ and $g_i=T_{\sqrt{r_0}}\lambda_i$. These functions have mean zero. Their total squared norm is at most $2\varphi(0)/\sqrt{1-r_0^2}<1.3$ times the squared speed norm, by the unweighted positive row bound at $r_0$. Since $T_s\lambda_i=T_{\sqrt u}g_i$, Cauchy–Schwarz after subtracting the constant gives
$$
 |T_s\lambda_i(z)|^2\le (K_u(z,z)-1)\|g_i\|_2^2 .
$$
Let $J(u)$ be the integral of $(e^{a(2+|z|^2)}-1)(K_u(z,z)-1)$. It is convex on $[0,2/3]$ with $J(0)=0$, by the nonnegative diagonal Hermite expansion. Explicitly
$$
 J(u)=\frac{1}{(1-u)^2}
 \left(\frac{e^{2a}}{1-2a(1+u)/(1-u)}-1\right)
 -\left(\frac{e^{2a}}{1-2a}-1\right).
$$
At $2/3$ it is at most $9((1-2a)^{-1}(1-10a)^{-1}-1)<0.022$. Thus the interaction increase is at most $1.3(3/2)(0.022)\rho/r_0<0.058\rho$ times the squared norm. This is less than $\rho\ell(1-\sqrt3/2)$. The local coefficient can only increase. This proves the active-plane gap throughout (1).

In extra coordinates use (S38). The weights depend only on the plane, so spectator Hermite degree $j$ multiplies the interaction by $\rho^j$. The equal-component block for $j\ge1$ has a gap by (6) and (5). For sum-zero degree one the form is $\rho$ times the squared-difference form of $K_+$, with only constants in the kernel and a gap by (3) and (S31)–(S32). Higher degrees have a gap by the row bound. These constant modes and the planar $br$ mode are precisely rotations. This proves the asserted dimension-independent gap.

## 4. A measurable barrier to continuous symmetry breaking

On each compact $I\subset(0,1)$ there are $\eta,b>0$ such that all planar balanced triples with orbit distance $d(A,T)<\eta$ satisfy
$$
 M_{q,\rho}(T)-M_{q,\rho}(A)\ge b\,d(A,T)^2
 \qquad(\rho\in I,\ q\text{ in (1)}).                            \tag{7}
$$
Distance is the minimum summed Gaussian symmetric difference over the tripod orbit. In particular at any parameter of (1) with a second global maximizing shape, it has a planar representative at distance at least $\eta$ on this band.

Use the nearest-moment alignment of (B11)–(B12). Write $e_i=1_{A_i}-1_{T_i}$ and let $L$ be the sum over transfers $T_i\to A_j$ of the integral of $(H_i-H_j)/(q-1)$, with $H$ evaluated at $T$. On $T_i$ the integrand is at least $b_I\min(1,x\cdot n_{ij})$ with $n_{ij}$ the inward pair normal. Indeed reflect the outer Gaussian across the pair plane. On its positive half the inner contrast is nonnegative. Restrict to $z=sx+\sigma u$ with $u$ in the fixed interior ball of the [saturated margin estimate](SMALL_POSITIVE_CORRELATION_INTERVAL.md), (A4). There $z$ is in the cone, and $P_i-P_j$ has a uniform positive lower bound by (A4) at rate $s$. Raising to the power $q-1$ preserves a uniform positive difference by compactness. The reflected density loses at least a constant times $\min(1,x\cdot n_{ij})$. Thus $L$ controls the ordinary quadratic regret up to a constant by boundedness and the normal Lipschitz bound for the quadratic score. In particular $L\ge c_I d(A,T)^2$ by (B5).

Suppose the deficit divided by $q(q-1)L$ has liminf at most zero for a sequence approaching the orbit with $L>0$. Pass to limits of $q,\rho$ and put $a=\sqrt L\to0$. By the normal-flux argument of (B12)–(B13), the measures $e_i\gamma/a$ have subsequential limits $\lambda_i$ on the rays with balanced signed speeds $f$, and
$$
                \tfrac12\rho\sum_{\rm edges}\int R_q f^2\,d\nu\le1
 \tag{8}
$$
at the limiting parameters. The moment variation is orthogonal to the rotational moment variations. To recall the compactness details, each directed transfer on a normal fiber has squared mass bounded by a constant times its first truncated normal moment. The projected densities divided by $a$ are bounded in $L^2(\nu)$, so there is no vertex atom. Transfers a fixed normal distance away have mass $O(a^2)$. The weighted tail bound (B3) passes mass and first moments. On compact interior subarcs the linear regret has normal derivative $\rho R_q$ with uniform Taylor remainder by smooth outer convolution. Filling a normal interval closest to zero minimizes cost at fixed transferred mass and gives the factor $1/2$ in (8). Exhaust the rays and use that the squared difference of the two opposite nonnegative densities is at most the sum of their squares.

The exact Taylor remainder after removing the linear loss and dividing by $q(q-1)$ is
$$
 \sum_i\int\int_0^1(1-t)(P_i+t T_s e_i)^{q-2}|T_s e_i|^2\,dt\,d\gamma .
 \tag{9}
$$
We show that after division by $a^2$ it converges to half the limiting weighted interaction of Section 3. On compact latent sets the normalized smoothed differences converge uniformly by the kernel formula, weak convergence and bounded total variation. The base probabilities are uniformly positive there.

For the tails split $e_i$ into a good part and a bad part. Keep all outgoing mass and incoming mass at distance at most two from $T_i$ in the good part. The bad part is nonnegative and has mass $O(a^2)$, since reflection of a point in the source cell across the pair plane belongs to the target. For $v=T_s e_i^{\rm bad}$, $\int v^2=o(a^2)$ by compactness of smoothing on the band. Indeed $e_i^{\rm bad}/a$ is bounded in $L^2$ and weakly null by shrinking support, and the operators are norm-continuous by their Hermite eigenvalues. The weight in (9) is bounded by $1+(tv)^{-1/5000}$ where $v>0$, since the interpolated probability includes the incoming $tv$. Thus the bad squared term is $o(a^2)$ by $\int v^{2-\delta}\le(\int v)^\delta(\int v^2)^{1-\delta}$ at $\delta=1/5000$.

For the good part use instead $1+((1-t)P_i)^{-1/5000}$. Its $t$ integral is bounded by a constant times $P_i^{-1/5000}$. The weighted product integral of kernels at two good inputs $x,y$ is at most $C_I K_\rho(x,y)$. Indeed their midpoint is within two of the convex cone, so in the proof of (3) the scaled mean is a cone point plus a bounded vector on this band. Equation (4) absorbs this bounded displacement. For bounded input pairs the latent tail of this ratio tends uniformly to zero by the same Gaussian domination. The remaining input pairs are controlled by (B2)–(B4), since $\int w_\alpha |e_i|/a$ is bounded with uniformly vanishing tails there. This proves tightness of the good squared term. Cauchy–Schwarz handles the mixed term, proving the claimed limit of (9).

By the assumed failure the limiting interaction is at least two. Together with (8) and the strict gap this forces a rotation, excluded by the moment gauge since the tripod moments span the plane. Zero speed cannot give interaction two. This contradiction proves (7). The argument is uniform on the stated compact parameter sets by subsequence extraction. For prescribed smooth compact facet speeds the same expansion uses their actual strip thickness as scale, with equality in the limiting linear cost for single signed strips. This also verifies (5) without a differentiability assumption at zero probability.

### Consequences at a global contact

If a compact set of correlations in $(0,1)$ has the tripod as unique global maximizer at $q=2$, then the same holds throughout an open neighborhood of that set at exponent two in the parameter plane. Otherwise take a converging sequence of offending parameters and a nontripod maximizer at each. Work in the plane by Section 2. A subsequence converges weakly in the relaxed class and smoothing converges strongly by compactness and operator-norm continuity. The limiting maximizer is ordinary by strict convexity. Uniqueness forces a tripod, and weak convergence to indicators implies convergence in label distance, contradicting (7). Apply this to compact subsets of the [near-one interval](THREE_CELL_TRANSVERSE_REFITTING.md)
\(1-2\cdot10^{-48}\le\rho<1\), including those meeting its left endpoint.
The same reasoning applies to the narrower intervals from
[separated triple ties](THREE_CELL_SEPARATED_TRIPLE_TIES.md),
[matched weights](THREE_CELL_MATCHED_TANGENTIAL_WEIGHTS.md) and the
[earlier comparison](THREE_CELL_NEAR_ONE_CLOCK_165.md). No uniform exponent width up to $\rho=1$ follows from compactness.

For any fixed $\rho$ at which the tripod wins uniquely at two, the first exponent above two with strict loss, interpreted as the infimum of such exponents, is greater than two and finite. Finiteness follows from the large-power comparison in Section 6. If this infimum lies in (1), at the infimum the tripod ties a distinct planar maximizer. Indeed strict loss is open and approaching maximizers admit a converging subsequence as above, separated by (7). This is a global contact test, without assuming monotonicity in $q$.

## 5. All bounded powers near zero correlation

For every finite $Q>1$ there is $\rho_Q>0$ such that the tripod wins uniquely for $1<q\le Q$ and $0<\rho<\rho_Q$. The uniformity down to one matters for the full exponent axis.

Work in the plane and write $U_i=T_s f_i/p$. Maximize the rescaled functional
$$
 \sum_i\int\frac{U_i^q-1-q(U_i-1)}{q(q-1)\rho}\,d\gamma .
$$
Uniformly over balanced fractions and $1<q\le Q$, this is
$\sum_i |b_i|^2/(2p^2)+o(1)$ as $s\to0$, where $b_i=\int x f_i\,d\gamma$. Indeed $|U_i-1|\le C s(1+|x|)$ by the Gaussian density formula. Jensen on the kernel relative to $f_i\,d\gamma/p$ gives
$$
 U_i(z)\ge\exp(-C(s^2+s|z|+s^2|z|^2))
$$
for $s$ small, using the uniform first and second moment bounds. The second derivative of the numerator divided by $q(q-1)$ is $U_i^{q-2}$. These bounds justify the uniform quadratic approximation by dominated convergence and $(U_i-1)/s=b_i\cdot z/p+o(1)$ on compact sets. The [three-vector width argument](GAUSSIAN_FINITE_AGREEMENT_AND_TRANSITION.md), Section 2, therefore forces all maximizing sequences to the tripod as in Section 4.

For exact uniqueness normalize the winner scores, subtracting their values at zero, as
$$
 L_i(x)=\frac p{s^2}\left[T_s\psi_q(U_i)(x)-T_s\psi_q(U_i)(0)\right],
 \qquad \psi_q(u)=\frac{u^{q-1}-1}{q-1}.
$$
With $w(x)=e^{\epsilon |x|^2}$ for small fixed $\epsilon>0$, these scores approach $b_i\cdot x$ in weighted supremum norm through one spatial derivative. Their derivatives on balanced segments approach $h\mapsto x\cdot\int y h_i(y)d\gamma(y)$ in operator norm from $\sum_i\int w|h_i|$ to the same weighted norm. Indeed the derivative kernel is the product of $(K_s(x,z)-K_s(0,z))/s$ and $(K_s(z,y)-1)/s$ integrated against $U_i(z)^{q-2}d\gamma(z)$. Use the preceding lower bound and the divided-kernel estimates in [the finite switch proof](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md), Section 2. The factors tend to $x\cdot z,z\cdot y$ and the weight to one, with domination by arbitrarily small Gaussian exponential weights times polynomials. For the scores themselves integrate from the constant fraction $p$.

The tripod is an adjusted winner by reflection. Its normalized pair margins on the source cell are bounded below by $b\min(x\cdot n_{ij},1)$ uniformly for small $s$. In the outer reflected integral used in Section 4 the density difference on the interior ball supplies a factor $\min(s x\cdot n_{ij},1)$. The inner probability difference supplies at least $c s$ there by (A4). Since $P_i\ge p$ inside its cone, the divided power difference of $\psi_q$ is bounded below by a positive constant times the probability difference, uniformly down to the logarithm at one. Division by $s^2$ gives the claim.

Compare any approaching maximizer to this exact reference as in Sections 4–5 of the finite switch proof. Specifically take the weighted label distance plus normalized price difference as scale, aligning the first moment difference of labels one and two. The reference prices are zero and the other normalized prices converge to zero by compact score convergence and balance. At a changed point the reference margin is at most a constant times the scale times $w$. Slicing the preceding normal bound on unit squares gives the weighted tail estimate (3) of that proof. The compact graph argument there reduces any nonzero normalized difference to equation (7) there at $c_0=0$. Only rotations solve that system and the gauge removes them, a contradiction. This proves the bounded-power claim.

Choose the small-correlation endpoint from this section uniformly for
\(1<q\le3\), decreasing it if necessary to lie below \(.92\).
Apply Section 4 to the closed band from that endpoint through
\(23/25=.92\), using [GPW2](THREE_CELL_GRAM_PRICES.md).
A compact segment inside the open set has positive distance from its
complement. Shrinking both widths gives \(\delta,\epsilon>0\) as in
Section 1, with no explicit width. The
[earlier interval](THREE_CELL_RADIAL_MIXTURES.md) gives the same
conclusion through \(.90365+\epsilon'\) with its own widths.
The lower-band argument requires no input near one.

## 6. A single exponent crossing at small correlation

### No return at very large powers

For each $b<1$ there is $K_b<\infty$ such that for $0<\rho\le b$ and $q\sqrt\rho>K_b$ even the parallel thirds beat the tripod. This uniformity prevents an unobserved return outside the bounded scaling window.

Write $h=\Phi^{-1}(2/3)$ and $a=s/\sigma$. For a planar tripod sector $T_i$ there is a constant $\kappa<1$ with
$$
 \Pr(Z+w\in T_i)\le\Phi(\kappa |w|-h)
 \quad\text{for all }w\in\mathbb R^2.                              \tag{10}
$$
Indeed, for $w\ne0$ the likelihood ratio is strictly increasing along $w$. Among sets of mass $p$ its integral is maximized uniquely by the corresponding halfspace, giving strict inequality with coefficient one. Near zero the upper directional slope of the probit is $|b_i|/\varphi(h)<1$, by strict directional thresholding. At infinity one inward projection of $w$ is at most $\sqrt3 |w|/2$, so the limsup of the ratio $(\Phi^{-1}(\Pr(Z+w\in T_i))+h)/|w|$ is also below one. Compactness gives (10) with $0<\kappa<1$.

The conditional cell probabilities for a tripod sector and a halfspace third are thus bounded above by $V=\Phi(\kappa a|Z|-h)$ and given by $W=\Phi(a Z_1-h/\sigma)$, respectively. For $z\ge L$,
$$
 \Pr(V>\Phi(az-h))=e^{-z^2/(2\kappa^2)},\qquad
 \Pr(W>\Phi(az-h))=\bar\Phi(z+h(1-\sigma)/s).
$$
The second argument shift is bounded by $h$. Choose $L$ so the first probability is at most one quarter of the second throughout this range, by the Gaussian tail bound. Integration of tails gives
$$
 \mathbb E V^q\le \Phi(aL-h)^q+\tfrac14\mathbb E W^q.
$$
But $\mathbb E W^q\ge\bar\Phi(L+1+h)\Phi(a(L+1)-h)^q$. The logarithmic difference of the two bases is at least $c_b s$ by the positive minimum derivative of $\log\Phi$ on the relevant compact interval. Thus $3\mathbb E V^q<2\mathbb E W^q$ for $qs$ sufficiently large. The two outside slabs already contribute the right side.

### The real branch through coexistence

Use $c=q^2\rho/(2p^2)$ and $J=p^{-q}M_{q,\rho}$. For large real $q$ and $0<c\le C$ the [finite-sample theorem](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md) holds with $m$ replaced by $q$. We detail the extension to avoid an interpolation assumption between integer maximizers.

1. Section 2 above supplies dimension reduction. The score derivative is still given by the two divided kernels with multiplier $(q-1)U_i^{q-2}/q$. For the power comparison of Section 2 of the finite proof, replace the difference of integer powers by $|x^r-y^r|\le r|x-y|\max(x,y)^{r-1}$ for $r\ge1$. All exponents used in those estimates tend to infinity. The Taylor expansions through the two correction orders in Sections 7 and 9 there use only the real logarithm on the central cutoff and the integrable upper bound for powers outside it.
2. In the tail argument there the $L^{q-1}$ triangle inequality and the positive weights of degree $q-2$ apply unchanged. Differentiating the translated probability power in (6) there only needs $q>2$. The limiting linear system, prices, compactness and normal comparison use no sample interpretation. At $c\to0$, a direct uniform reduction is $J=\sum e^{c|b_i|^2}+O_C(c/q)$: compare $U_i$ with $e^{\alpha_i/q}$ as in the divided-kernel proof, where $\alpha_i=\sqrt{2c} b_i\cdot Z$. The bases differ by $O_C(c e^{\eta|Z|^2}/q^2)$ for arbitrarily small fixed $\eta$, and raising to $q$ costs at most $q e^{K_C(1+|Z|)}$. This also supplies the real analogue of the small-$c$ input to Section 6 there.
3. The two constrained maxima in fixed neighborhoods of coexistence remain unique up to symmetry. Differentiability of their values by freezing endpoint optimizers holds for changes of the exponent as well. At each finite positive parameter the functions $u^q$ and $u^q\log u$ extend continuously at zero on bounded $u$ intervals, locally uniformly for $q>1$. The smoothings are compact and continuous in operator norm. This gives continuity of the partial derivatives needed for the difference quotients.

It follows in particular that at fixed large real $q$ there is one transition on $0<c\le C$ for any fixed $C>c_*$. Its location is
$$
 c(q)=c_*+\lambda_*/q+\mu_*/q^2+o(q^{-2}) .
$$
This expansion by itself does not prove that the boundary has a single intersection with a horizontal correlation line.

Fix $\rho$ and now vary $c$ by changing $q=\sqrt{2p^2 c/\rho}$. For a fixed competitor, $U_i=T_s f_i/p$ is constant along this variation. The derivative of the normalized value is
$$
 \frac{q}{2c}\sum_i\mathbb E[U_i^q\log U_i]
   =\sum_i |b_i|^2 e^{c|b_i|^2}+o(1)
 \tag{11}
$$
uniformly on compact positive $c$ intervals as $\rho\downarrow0$. Indeed $q\log U_i\to\alpha_i$ in the sense of a uniform vanishing difference on compact latent sets. For domination, $U_i\ge1$ gives $q\log U_i\le K_C(1+|Z|)$ and $U_i<1$ gives $q U_i^q|\log U_i|\le1/e$. Then $\mathbb E[\alpha_i e^{\alpha_i}]=2c|b_i|^2 e^{c|b_i|^2}$.

The difference of the two branch derivatives in (11), displaced minus centered, stays positive on a fixed sufficiently small interval about $c_*$ by the limiting transverse slope and convergence to the limiting fans. The two constrained values have opposite ordering at its ends. There is exactly one crossing on that interval for every sufficiently small $\rho$. Choose $C$ so large that $\sqrt{2p^2 C}>K_{1/2}$. Beyond $C$ the slab comparison excludes the tripod. On the remainder of $0<c\le C$ outside the crossing interval, all sufficiently large $q$ are classified by the real version of the finite theorem. All smaller $q>1$ are covered simultaneously by Section 5. This proves the claimed single exponent boundary. Substituting $q_c^2\rho/(2p^2)=c(q_c)$ and expanding the positive square root gives (2). In particular $q_c\sqrt\rho\to\sqrt{2c_*/9}$.

## 7. A local instability at the opposite end of the correlation axis

Here $\sigma=\sqrt{1-\rho}\downarrow0$. The key distinction is between the cost of restoring the masses near the vertex and the gain from translating the whole tripod. At very high powers the vertex has very small marginal value. This argument uses a translation before mass repair as in the [positive-radius erosion comparison](MANY_SAMPLE_GAUSSIAN_EROSION.md), Section A3, but measures the gain and cost at the actual parameters.

### Gain before repair

Write $F(x)=\sum_i P_i(x)^q$ for the tripod and translate its vertex by $t e$, with $|e|=1$. The resulting objective is $\int F(x-te/s)\,d\gamma(x)$. By threefold symmetry its first derivative at zero vanishes and its second derivative is
$$
                    \frac1{2s^2}\int (|x|^2-2) F(x)\,d\gamma(x).
 \tag{12}
$$
On every ray $F$ is nondecreasing. Order the three site projections on that ray. As the displacement increases the largest-score site's winning probability increases and the smallest one's decreases, by the inequalities defining the cones. Reflection orders the probabilities in the same order as the projections. Thus the sorted probability vector increases in majorization, proving the assertion by convexity.

Put $R=\sigma\sqrt{2\log q}/s$, $w=\min(R,1)/10$. Take directions inside one sector at angle between $w$ and $2w$ from a bounding ray. At radial coordinate at most one the nearer inward projection is at most $R/5$, so the largest probability is at most $\Phi(\sqrt{2\log q}/5)$. Hence $F=o(1)$ there as $q\to\infty$, uniformly by Gaussian tails. At radius at least $B=50(1+R)$ both projections are at least $2R$ since $\sin w\ge w/2$. Thus the leading probability is at least $1-2\bar\Phi(2\sqrt{2\log q})$, giving $F\ge1-o(1)$. Express the radial covariance in (12) as half the expected product of the differences for two independent radii. All contributions are nonnegative by monotonicity. Restricting one radius to $[0,1]$ and the other to $[B,\infty)$ gives a lower bound $c w e^{-B^2/2}$ after angular integration. In particular for every $\eta>0$, for $\rho$ close enough to one and $q$ large enough, the second derivative is at least
$$
                              c_\eta \sigma q^{-\eta}.             \tag{13}
$$
Indeed $w\ge c\sigma$ and $B^2\le C(1+\sigma^2\log q)$ in this range.

### Restoring all masses

Let $H_i^t$ be the scores $T_s[(T_s1_{T_i+te})^{q-1}]$. In $|x|\le4\sigma$ and $|t|\le\sigma$, for every fixed $\eta>0$,
$$
 q\left(|\nabla_x H_i^t(x)|+|\partial_t H_i^t(x)|\right)
                    \le C_\eta \sigma^{-1} q^{-1/3+\eta}.          \tag{14}
$$
To prove this, write $H_i^t(x)=\mathbb E P_i(sx+\sigma Z-te/s)^{q-1}$ and differentiate the translated outer density. This costs $C|Z|/\sigma$ inside the integral for $s$ near one. At any argument $y$ one of the two inward projections is at most $(\sqrt3/2)|y|$. Hence the probability in the integrand is at most $\Phi((\sqrt3/2)(|Z|+6))$. For small fixed $\delta>0$ split at $|Z|=(1-\delta)\sqrt{2\log q}/(\sqrt3/2)$. Inside, the power decays faster than any power of $q$ by the lower Gaussian tail bound. Outside, the first absolute moment tail is $q^{-4(1-\delta)^2/3+o(1)}$. Taking $\delta$ sufficiently small proves (14).

The translation creates mass errors at most $C|t|$ by the shifted Gaussian density. Route them along two of the three interfaces. On each translated ray between distances $\sigma$ and $2\sigma$ from the new vertex take a strip on the required side of thickness at most $C|t|/\sigma$ and of the exact mass needed. The Gaussian density is bounded below there, and for $|t|$ sufficiently small compared with $\sigma^2$ the two patches are disjoint and involve only the intended pair. At the original ray the unshifted scores tie. By (14) the adjusted change in the objective from the repair is bounded below by
$$
                        -C_\eta t^2\sigma^{-2} q^{-1/3+\eta}.      \tag{15}
$$
Indeed convexity bounds it below by the linear score change at the translated partition, and the strip points are within $O(|t|/\sigma)$ of the old ray. No loss independent of $t$ is introduced.

Compare (13) and (15). Given $\epsilon>0$, choose $\eta>0$ with $(9+2\epsilon)(1/3-2\eta)>3$. Then for every $q\ge\sigma^{-9-2\epsilon}$ the ratio of the cost bound to the quadratic gain is $O_\eta(\sigma^{-3}q^{-1/3+2\eta})=o(1)$. For each such pair of parameters take $t$ arbitrarily small to realize the positive second-order gain. This proves failure of local optimality, also in higher dimensions by taking cylinders. In particular as $\rho\uparrow1$ the first exponent above two giving strict global loss has infimum at most $(1-\rho)^{-9/2-\epsilon}$ for every fixed $\epsilon>0$ and all sufficiently late correlations. There is no matching lower bound here.

## Scope and evidence

The real exponent arguments are analytic. For the constants in Section 3 one may use $\sqrt3<1.74$, $\sqrt{2\pi}<2.51$ and the rational bounds on $\pi$ there. The smaller of the two lower bounds for the bracket at $\rho=1/2$ in the large-correlation comparison is $1.5\cdot0.89\cdot1.5-2=0.0025$. The input global quadratic comparison through $.92$, the near-one comparison and the [first switch](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md) retain their own proof dependencies and review limits. The interval (1) controls local stability only. On the remaining classical PIS band a first global contact with a distant tripod competitor still needs to be excluded or exhibited. Neither an effective global exponent width about two nor monotonicity of the winner in the exponent at all correlations is established.
