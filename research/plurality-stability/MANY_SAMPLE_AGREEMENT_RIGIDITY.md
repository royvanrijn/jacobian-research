# Rigidity and sensitivity of Gaussian agreement with many observations

**Research proposal for independent verification, 12 December 2026**

The question comes from the closing paragraph of the [many-sample paper's status note](../../results/gaussian-many-sample-agreement/README.md). [The published preprint](../../results/gaussian-many-sample-agreement/published/paper.pdf) identifies the first-order optimum and refutes the many-observation simplex proposal. It leaves optimizer classification and the exact finite-sample maximum separate. The arguments below address the classification, give a worst-case perturbation law, and rule out two natural candidates for exact finite-sample optimality. They have not been independently refereed. Priority is unverified.

## Results in brief

- For a **fixed** balanced partition, agreement divided by the one-halfspace benchmark converges to the number of its halfspace cells. The possible limits are 0, 1 and 2. Optimality at leading order is equivalent to having two opposite halfspace cells. The equal-mass subdivision of the remaining strip is arbitrary.
- For partitions varying with sample size and dimension, two distinguished cells must approach opposite halfspaces in Gaussian measure. There is also a necessary and sufficient condition on their conditional probability quantiles. Ordinary convergence in measure alone is insufficient.
- For a halfspace cell I derive an exact asymptotic worst-case loss for a given small deletion budget. Its scale changes at correlation $1/2$. This gives examples attaining every limiting ratio between 0 and 2 while converging in measure to the same partition.
- For $k\ge4$ in dimension at least two, ordinary quantile slabs lose to a transverse subdivision for all sufficiently large finite sample counts. For even $k\ge4$ one can improve the central pair for **every** $m\ge2$. The transverse subdivision can itself be improved by bending a boundary.
- A comparison for agreement conditional on all observations remaining in a convex set supplies the even-$k$ theorem. Its balance hypothesis concerns the conditional marginal, which needs care in applications.

## 1. Set-up

Fix $k\ge3$ and $0<\rho<1$. Put $s=\sqrt\rho$, $\sigma=\sqrt{1-\rho}$, $a=\sigma/s$, $\alpha=a^2$, $L=1/a$, $p=1/k$, and $h=\Phi^{-1}(1-p)>0$. Use independent standard Gaussians $X,Z_1,\ldots,Z_m$ and observations $Y_j=sX+\sigma Z_j$. For a measurable cell $A$ of Gaussian mass $p$ set
$$
 P_A(x)=\Pr(sx+\sigma Z_1\in A),\qquad J_m(A)=\mathbb E[P_A(X)^m].
$$
Write $H=\{y_1>h\}$, $H_m=J_m(H)$ and $M_m=\sum_i J_m(A_i)$. A halfspace always means one up to Gaussian null sets. Define
$$
 u=\bar\Phi^{-1}(1/m),\qquad b=(h+\sigma u)/s,\qquad
 B(z)=\Phi(Lz-h/\sigma).
$$
Here $u,b$ depend on $m$. Let $Q_A(z)$ be the increasing rearrangement of $\Phi^{-1}(P_A(X))$ under standard one-dimensional Gaussian measure. Equivalently, take its usual quantile at probability $\Phi(z)$.

## 2. A one-crossing argument

**Lemma.** $Q_A$ is nondecreasing and $L$-Lipschitz. Consequently
$$
 d_A(z)=Lz-h/\sigma-Q_A(z)
$$
is nondecreasing and $L$-Lipschitz. The variables $B(Z)$ and $\Phi(Q_A(Z))$ have the same mean $p$, and the second is smaller in convex order.

**Proof.** Differentiation of the Gaussian kernel in any unit direction $v$ gives
$$
 \partial_v P_A(x)=L\,\mathbb E[\langle Z_1,v\rangle 1_A(sx+\sigma Z_1)] .
$$
Among events of probability $r$, the maximal absolute first moment of a standard normal coordinate is $\varphi(\Phi^{-1}(r))$, by taking an upper or lower tail. Thus $\Phi^{-1}P_A$ is $L$-Lipschitz. Gaussian isoperimetry says the radius-$t$ enlargement of a set of mass $\Phi(z)$ has mass at least $\Phi(z+t)$. Apply it to a sublevel set to get $Q_A(z+t)\le Q_A(z)+Lt$. This argument also applies with generalized quantiles. See [Ledoux's review, opening section](https://perso.math.univ-toulouse.fr/ledoux/files/2024/01/Gaussian-isoperimetry.pdf).

Both means equal $p$ by total probability. The increasing function $\Phi(Q_A)$ is above $B$ before their crossing and below it afterwards, with intervals of equality allowed. Subtract a supporting line of the convex test function at the common crossing value and integrate. The inequality is strict for strictly convex tests unless the two quantiles agree. This also proves $J_m(A)\le H_m$.

**A uniform upper envelope.** There is $C=C(p,\rho)$ such that for every sufficiently large $z$ and every cell,
$$
 d_A(z)\ge-C\bar\Phi(z).                                                    \tag{1}
$$
In fact if $d_A(z)=-v<0$, then on $[-1,1]$ the excess $\Phi(Q_A)-B$ has integral at least $c\min(v,1)$ for some fixed $c>0$. The negative part can occur only above $z$ and has integral at most $\bar\Phi(z)$. This proves (1).

## 3. The moving extreme quantile

For each fixed $t\in\mathbb R$ use $z=b+t/b$. Normal tail ratios give
$$
 m\bar\Phi(Lz-h/\sigma)\longrightarrow e^{-t/\alpha},
 \qquad
 \frac{\varphi(z)}{b\bar\Phi(b)}\longrightarrow e^{-t}.
$$
Hence $H_m/\bar\Phi(b)\to\int_{\mathbb R}e^{-t-e^{-t/\alpha}}dt=\Gamma(1+\alpha)$. For clarity, this convergence is tight on the $t$ scale. On the right the scaled normal weight is bounded by $2e^{-t}$. For $b/2\le z\le b$, the Gaussian hazard function at arguments between $Lz-h/\sigma$ and $u$ is bounded below by $u/3$ for large $m$. Thus $m\bar\Phi(Lz-h/\sigma)\ge \exp(c|t|)$ with a constant depending only on $\rho$. Below $b/2$ the powered posterior is at most $\exp(-m^{3/4+o(1)})$.

The same outer-tail upper bounds, allowing a fixed constant factor in the left-tail estimate, apply uniformly to $\Phi(Q_A(z))^m$. Indeed, (1) on $z\ge b/2$ allows an upward shift in its normal argument of at most $C\bar\Phi(b/2)=o(1/u)$. Below $b/2$ use monotonicity at $b/2$. In particular the integral of the positive part of $\Phi(Q_A)^m-B^m$ is $o(H_m)$ uniformly. On every bounded $t$-interval this follows from the same vanishing shift and normal tail ratios. Then discard the outer tails.

**Single-cell criterion.** For any sequence $A_m$ of mass $p$, in arbitrary finite dimensions,
$$
 \frac{J_m(A_m)}{H_m}\to1
 \quad\Longleftrightarrow\quad
 u\,d_{A_m}(b+t/b)\to0\quad\text{for every fixed real }t.                 \tag{2}
$$
Sufficiency follows by inserting the shifted quantile in the preceding limit and using tightness. For necessity the negative part of $u d$ vanishes by (1). If $u d\ge\epsilon>0$ at one fixed $t$ on a subsequence, it remains at least $\epsilon$ throughout $[t,t+1]$ in the scaled coordinate. The powered posterior there is bounded in the limit by $\exp(-e^{\epsilon-t'/\alpha})$ at $t'$ in that interval. The lost mass is a positive fraction of $H_m$ and the positive part elsewhere is $o(H_m)$. This proves (2). By monotonicity one may test just all positive integers $t$.

**Rigidity for a nonzero share.** If $J_m(A_m)\ge cH_m$ for some fixed $c>0$, then
$$
 [d_{A_m}(b/2)]_+=O_c(1/u),\qquad
 H_2-J_2(A_m)=O_c(1/u).                                                   \tag{3}
$$
Otherwise a subsequence with $u d(b/2)\to+\infty$ makes the integrand tend to zero on every bounded $t$-interval, contradicting tightness and the lower bound. On $z\le b/2$ bound $(B-\Phi(Q_A))_+$ by $\varphi(0)[d_A(b/2)]_+$. Above it use the normal tail. The integral of the absolute difference is twice the integral of the positive part by equality of the means. This proves (3) by the Lipschitz bound for the square on $[0,1]$. If $J_m/H_m\to1$, (2) improves these estimates to little-oh.

By [Mossel–Neeman, Theorem 1.4](https://arxiv.org/pdf/1210.4126#page=4), applied to the two equal indicators at fixed correlation $\rho$, the cell is within $o(1)$ Gaussian mass of a halfspace. The soft affine approximation in their statement can be thresholded at $1/2$ at a cost of at most twice its $L^1$ error, and moving the boundary to restore mass $p$ costs at most the resulting error. Constant approximations cannot have error tending to zero. This argument is dimension independent.

An optional rate is $O_c(\sqrt{\log u/u})$ in symmetric difference. To use [Eldan, Corollary 4 with $q=2$](https://arxiv.org/pdf/1307.2781#page=5), first observe that the halfspace oriented by the cell's barycentre also approaches it. The barycentres of two sets differing by mass $\delta$ differ in norm by at most $\sqrt{\delta}$ by directional Cauchy–Schwarz. The approximating halfspace has barycentre norm $\varphi(h)>0$, so the directions converge. Eldan's small-distance condition is now satisfied. His lower bound for the two-copy deficit is a positive constant times $\delta^2/|\log\delta|$, yielding the stated rate.

## 4. Classifying partitions

For a fixed cell, a positive limsup of $J_m/H_m$ forces it to be a halfspace by (3). For example, the barycentre argument fixes the orientation uniquely. For a halfspace the ratio is exactly one. A fixed partition therefore satisfies
$$
 \lim_{m\to\infty}\frac{M_m}{H_m}=\#\{\text{halfspace cells}\}.              \tag{4}
$$
Disjoint positive-mass halfspaces have opposite normals. Thus there are at most two, and two have the form $\{v\cdot y>h\}$ and $\{v\cdot y<-h\}$.

For moving partitions, order the cells by $J_m$ at each $m$. The third-largest contribution is $o(H_m)$ uniformly. Otherwise along a subsequence three cells approach halfspaces. Each pair of their approximants has intersection of vanishing Gaussian mass. The intersection probability is a continuous function of the inner product of their unit normals, strictly positive unless that product is $-1$. Three unit vectors cannot have all three inner products tending to $-1$, by squaring the norm of their sum.

It follows that $M_m/H_m\to2$ **if and only if** both leading cells satisfy (2). In this case their approximating normals become opposite and a common opposing pair can be used, with $o(1)$ error by continuity of Gaussian halfspace distance in the angle. The middle labels can be moved into the complementary strip at total cost $o(1)$ and rebalanced by nonatomicity. For $k=3$ this fixes the whole partition up to rotation, label permutation and a vanishing amount of mass. For larger $k$ it leaves a free subdivision. The condition in (2) is a distributional characterization for moving cells. The next section explains why a statement solely about convergence in ordinary measure would be false.

For any fixed unequal masses, the same proof at the largest mass shows a related dichotomy. A smaller cell has halfspace benchmark of relative order $\exp(-c\sqrt{\log m}+O(1))$ by the explicit equivalent above. If there is a unique largest mass, the optimal leading constant relative to its benchmark is one. If the largest mass occurs at least twice, the constant is two. Place a largest cell, or two tied largest cells, at the ends of a coordinate and split the remainder as prescribed. Here the number of cells is fixed.

## 5. The sharp worst-case mass scale

For mass-$p$ competitors define the one-sided budget $\delta(A)=\gamma(H\setminus A)=\gamma(A\setminus H)$. Set $r=h+2\sigma u$ and
$$
 D_m=
 \begin{cases}
 \bar\Phi(r),&0<\rho\le1/2,\\
 \sigma e^{-b^2/2}/m,&1/2<\rho<1.
 \end{cases}
$$
This is $m^{-\nu+o(1)}$ with $\nu=4(1-\rho)$ in the first case and $\nu=1/\rho$ in the second. The displayed exact normalization matters at the changeover.

**Proposed sharp formula.** For any fixed $C\ge0$, uniformly over finite dimensions including one,
$$
 \lim_{m\to\infty}
 \inf_{\substack{\gamma(A)=p\\\delta(A)\le C D_m}}
 \frac{J_m(A)}{H_m}
 =
 \frac1{\Gamma(\alpha)}
 \int_0^\infty w^{\alpha-1}\exp\{-w-\Psi_C(w)\}\,dw
 =:F_\rho(C),
$$
where
$$
 \Psi_C(w)=
 \begin{cases}
 C^{1/(2\sigma^2)}/w,&\rho\le1/2,\\
 Cw^{-\alpha},&\rho>1/2 .
 \end{cases}
$$
In particular $o(D_m)$ deletions are harmless. Budgets of a fixed positive multiple can lose a nonvanishing fraction. This is a worst-case guarantee, not a necessary bound on every optimal sequence.

**Proof of the lower bound.** Condition on the first coordinate $X_1=x=b+t/b$ of the common latent Gaussian. Let $D=H\setminus A$ and write $d(y)$ for the standard Gaussian measure of its slice at first coordinate $y$. Then $0\le d\le1$ and $\int d\,\varphi\le C D_m$. The other coordinates of one observation are still standard after averaging over the other latent coordinates. Thus Jensen's inequality gives
$$
 \mathbb E[P_A(X)^m\mid X_1=x]\ge (B(x)-R(x))^m,\qquad
 R(x)=\int d(y)\,\ell_x(y)\varphi(y)\,dy,
$$
where $0\le R\le B$ and the likelihood ratio is
$$
 \ell_x(y)=\sigma^{-1}\exp\left(\frac{x^2}{2}
        -\frac{\rho}{2\sigma^2}(y-x/s)^2\right).
$$
For $\rho>1/2$ its maximum gives $mR(x)\le C\exp((x^2-b^2)/2)\to Ce^t$.

For $\rho\le1/2$ take $C>0$ and choose $r_C$ by $\bar\Phi(r_C)=C\bar\Phi(r)$. Then $r_C=r-(\log C)/r+o(1/u)$. The likelihood increases up to $x/s$, and
$$
 x/s-r_C=(1/\rho-2)\sigma u+(1/\rho-1)h+o(1)>0
$$
eventually, including at the boundary since $h>0$. Below $x/s$, the largest integral at the given mass is bounded by the mass of the upper tail from $r_C$, with at most $\bar\Phi(x/s)\sup\ell_x$ extra error. Indeed on $y<r_C$ the likelihood is at most $\ell_x(r_C)$ and on $[r_C,x/s]$ it is at least that value. Any excess mass below the cutoff can be paid for by vacancies on that interval and the reference mass above the maximum. Above $x/s$ one can bound the error by another $\bar\Phi(x/s)\sup\ell_x$. Both errors times $m$ vanish since
$$
 m\bar\Phi(x/s)\sup\ell_x
 \ \ll\ (m/x)\exp(-\sigma^2 x^2/(2\rho)).
$$
The exponent in $u^2/2$ on the right, after inserting $m$, is $1-\alpha^2$, negative below $1/2$. At equality the additional linear term in $u$ from $h>0$ gives decay. Finally
$$
 m\bar\Phi((r_C-sx)/\sigma)\to C^{1/(2\sigma^2)}e^{t/\alpha}.
$$
This uses $u/(\sigma r)\to 1/(2\sigma^2)$ and $su/(\sigma b)\to1/\alpha$. The $C=0$ case is immediate.

In both regimes combine the bound on $mR$ with $m(1-B(x))\to e^{-t/\alpha}$. Fatou on the rescaled integral gives the asserted lower bound after setting $w=e^{-t/\alpha}$ and dividing by $\Gamma(1+\alpha)$. The estimates hold for any sequence of competitors and dimensions.

**Attainment.** In the first regime delete $[r_C,\infty)$ along the first coordinate. In the second delete an interval of Gaussian mass $CD_m$ starting at $b/s$. This interval exists and has length $o(1/u)$ because
$$
 \frac{D_m}{\bar\Phi(b/s)}=m^{\alpha^2-1+o(1)}\to0.
$$
For bounded $t$ the likelihood on the interval is $(1+o(1))\sigma^{-1}e^{x^2/2}$ uniformly. The deleted conditional mass thus attains the limiting bound in each case.

Restore balance by adding the adjacent interval $[h-\eta_m,h]$ of mass $CD_m$. Here $\eta_m=O(D_m)$ and its conditional contribution times $m$ is $O_t(u\eta_m)=o(1)$. The examples depend on one coordinate, so Jensen is exact. The halfspace starting at $h-\eta_m$ bounds their posterior above, and the same tightness proof from Section 3 applies since $\eta_m=o(1/u)$. Integration proves attainment.

The function $F_\rho$ decreases continuously from 1 to 0. Perturb both opposing tails by the construction, swapping each added strip with its removed mass in an adjacent middle label. All middle cells converge in measure to bounded intervals in one coordinate, so Section 3 forces their contributions to be $o(H_m)$. This realizes $2F_\rho(C)$ for every fixed $C$. A diagonal choice $C\to\infty$ sufficiently slowly realizes zero as well. In particular every limiting ratio in $[0,2]$ occurs along partitions approaching the same quantile slabs.

## 6. A comparison under convex conditioning

**Claim.** Let $K$ be a convex set of positive Gaussian probability and condition on $Y_j\in K$ for every $j$. For any measurable $A\subseteq K$ put
$$
 \pi=\Pr(Y_1\in A\mid Y_1,\ldots,Y_m\in K).
$$
The conditional probability of all observations in $A$ is at most the ordinary $m$-copy probability for a halfspace of mass $\pi$ at the original correlation. More generally the conditional latent posterior is dominated in convex order by the halfspace posterior of mean $\pi$.

**Proof.** Write $q(x)=P_K(x)$. By [Prékopa's marginal theorem](https://arxiv.org/abs/1404.5886), $q$ is log-concave. The latent variable after conditioning has density proportional to $\varphi_d(x)q(x)^m$. For a given latent $x$ the independent observation noises now have the standard Gaussian law conditioned to $(K-sx)/\sigma$. Both this noise law and the tilted latent law have log-concave densities relative to their standard Gaussian laws. Each is a 1-Lipschitz image of a standard Gaussian by [Caffarelli's contraction theorem, as stated by Fathi, Gozlan and Prod'homme, Theorem 1](https://arxiv.org/pdf/1904.06053#page=1). If using the compact-support formulation, intersect each target with expanding balls and renormalize. The maps are equicontinuous, their values at zero are bounded by tightness of the target laws and the Lipschitz bound, and a locally uniform subsequential limit has the desired pushforward.

Let $P=P_A/q$. We may take $0<\pi<1$. Differentiating the ratio of the two unconditioned integrals gives
$$
 \partial_v P(x)=L\,\mathrm{Cov}_x(1_A(Y_1),\langle Z_1,v\rangle)
$$
under the conditioned noise law. Represent the scalar projection by a 1-Lipschitz function of a standard Gaussian. Its increasing normal quantile $g$ is 1-Lipschitz by isoperimetry. The largest covariance with an event of probability $P(x)$ occurs for an upper tail, allowing randomization on level sets. For the upper tail the covariance is at most that of the standard normal, since $z-g(z)$ is increasing and has nonnegative covariance with the upper-tail indicator. Change $v$ to $-v$ for the opposite inequality. Thus $|\partial_vP|\le L\varphi(\Phi^{-1}(P))$.

Compose the probit with the 1-Lipschitz transport for the tilted latent law. It is $L$-Lipschitz on a standard Gaussian space. The one-crossing proof in Section 2 applies with mean $\pi$. Conditional independence gives the claimed $m$th power comparison. This same argument gives a convex order bound for any convex test integrable on $[0,1]$.

## 7. Consequences for finite-sample optimization

**Even $k\ge4$, all $m\ge2$, dimension at least two.** Take the two central cells of the usual quantile slabs. Their union is a symmetric strip $K=\{|y_1|\le c\}$ of Gaussian mass $2/k$. Split it at $y_2=0$ instead of $y_1=0$. Both old and new splits have the required unconditional masses. By reflection each also has conditional marginal $1/2$ given all samples in $K$. The new split attains the conditional bound for both labels by independence of the second coordinate. The old one is strictly below it.

To see strictness, write the old conditional posterior odds as the ratio of the integrals of $\exp(sxy/\sigma^2-y^2/(2\sigma^2))$ on $[0,c]$ and $[-c,0]$, with $x=X_1$. Its log-odds have absolute value at most $2sc|x|/\sigma^2$. The absolute probit is consequently $O(\sqrt{1+|x|})$ by Gaussian tails. Under the tilted latent law $x$ has density bounded by a fixed multiple of the standard Gaussian density for fixed $m$. The probit therefore has tails at most $C_m e^{-c_m t^4}$ for large $t$. It cannot have the nondegenerate Gaussian law of the halfspace probit. Strict one-crossing for the power $m$ gives strict improvement.

**All $k\ge4$ for large $m$.** Keep the two extreme halfspaces and divide $|y_1|\le h$ into $k-2$ quantile cells in coordinate two. The two outer contributions are unchanged. Any old interior interval has length strictly below $2h$, so its posterior is uniformly bounded by some $r_0<r_*=2\Phi(h/\sigma)-1$. For a new outside interval in the second coordinate the posterior approaches $r_*$ as $x_1\to0$ and $x_2$ tends to the corresponding infinity. A positive-measure set has posterior above $(r_0+r_*)/2$. Its contribution eventually dominates the sum of all the old interior contributions.

**A further strict improvement.** The transverse subdivision just constructed cannot be a finite-$m$ maximizer. For a cell $A$ its marginal score for relabelling an observation at $y$ is $G_A(y)=m\,T_s[(T_s1_A)^{m-1}](y)$, where $T_s$ is conditional Gaussian smoothing. This is the derivative by self-adjointness, and convexity bounds every net gain below by the linear gain. On the boundary $y_1=h$, the outer cell's score is constant in $y_2$. The adjacent cell with the uppermost second-coordinate interval has score strictly increasing in $y_2$ because the posterior factors and positive-correlation smoothing preserves strict increase of that factor. Choose two different finite values inside that same interval. Move a small patch from the outer to the interior cell at the larger value and an equal-mass patch the other way at the smaller. Continuity and the strict score difference guarantee positive net linear gain. This preserves balance. This last comparison uses the full transverse construction, even when the previous central-pair argument would suffice to beat the old slabs.

The actual finite-$m$ optimizer is still unknown here. A [separate rotation argument](GAUSSIAN_FINITE_AGREEMENT_AND_TRANSITION.md) now excludes parallel slabs even for three labels at every finite $m\ge2$. Its Section 1a proves the exact central-pair improvement directly without the convex-conditioning argument above. The two-observation simplex question remains separate.

## Verification notes

Run [check_many_sample.py](check_many_sample.py) with Python 3 and SciPy from this directory. The [retained output](many_sample_agreement_diagnostics.txt) comes from the original chat run. The companion check integrates the one-dimensional perturbed sets for five correlations, on both sides of $1/2$ and at it, and compares with the limiting integral. At $C=1$ the predicted ratios range from about $0.6474$ at $\rho=.25$ to $0.1485$ at $\rho=.75$. For $k=4,\rho=.5,m=4$ the two middle terms together change from about $0.01522$ to $0.03818$. The outer terms cancel in that comparison. These are floating-point diagnostics. In very thin intervals the check uses local density approximations to avoid subtraction of nearly equal numbers.

The highest-value independent checks are the quantile tightness needed for (2), the likelihood cutoff at exactly $\rho=1/2$, and the use of the conditional marginal in Section 6. The argument for fixed partitions needs only Sections 1–4. The mass-law and convex-conditioning arguments can be reviewed separately.
