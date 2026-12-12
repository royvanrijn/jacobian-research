# Finite Gaussian agreement and the three-label transition

The [many-sample theorem](../../results/gaussian-many-sample-agreement/README.md)
gives the leading optimum at fixed positive correlation. At every finite
sample count, a small tilt strictly improves parallel slabs. A different
limit, with correlation of order $m^{-2}$, gives a centroid problem with
a single transition. All arguments below are internal and await independent review.

## 1. A strict perturbation at every finite sample count

Write $\Phi,\varphi$ for the standard normal distribution function and density, and $\gamma$ for standard Gaussian measure. Let $m\ge2$ and let $Y_1,\ldots,Y_m$ be centered Gaussian vectors in $\mathbb R^d$, $d\ge2$, with $\operatorname{Cov}(Y_i,Y_j)=R_{ij}I_d$. Suppose $R$ is a positive definite correlation matrix with nonnegative entries and at least one strictly positive off-diagonal entry. For a partition $\mathcal A$, write
$$
 M(\mathcal A)=\sum_{A\in\mathcal A}\Pr(Y_1,\ldots,Y_m\in A).
$$

Suppose a single cell is the strip $a<x_1<b$, with $a,b$ finite. Suppose each remaining cell lies on one side of the strip, up to null sets. There are arbitrarily small perturbations in Gaussian symmetric difference preserving every individual cell mass and strictly increasing $M$. Hence for every $m\ge2$, $k\ge3$ and $0<\rho<1$, the balanced parallel quantile slabs are never locally optimal for equicorrelated observations in dimension at least two. This includes three labels. The result also applies to the same one-dimensional rule after adjoining a dummy coordinate.

**Proof.** Leave all left cells fixed. Rotate the right cells together, replacing the condition $x_1>b$ by $x_1\cos\theta+x_2\sin\theta>b$, and take the middle cell to be the complement of the union. Temporarily the two outside families can overlap. Their individual agreement probabilities are unchanged by rotation invariance.

Write $X_i=Y_{i,1}$ and $Z_i=Y_{i,2}$. These vectors are independent with law $N(0,R)$. Put $U=-X$, $V=X\cos\theta+Z\sin\theta$ and $t=1-\cos\theta$. The middle probability is
$$
 F(t)=\Pr(U_i\le-a,\ V_i\le b\text{ for all }i).
$$
The within-block covariances equal $R$ and the cross-block covariances equal $(-1+t)R$. For $0<t<1$ the full covariance is positive definite. Differentiating with respect to the cross entries gives
$$
 F'(t)=\sum_{i,j}R_{ij}\,\varphi_{(-1+t)R_{ij}}(-a,b)
 \Pr(\text{all other inequalities}\mid U_i=-a,V_j=b),
$$
where $\varphi_r$ is a standard bivariate Gaussian density with correlation $r$. Indeed, varying an off-diagonal covariance entry and its transpose differentiates the Gaussian density by the corresponding mixed spatial derivative, as follows by Fourier transformation. Integrate twice over the rectangle. This is [Plackett's identity](https://doi.org/10.1093/biomet/41.3-4.351) and also proves the version used here.

For $i\ne j$ the conditioning pair stays nonsingular at $t=0$. In the limiting conditional distribution $X_i=a$ and $X_j=b$, the two unused inequalities on these coordinates are strict, and the remaining $m-2$ coordinates have a positive definite conditional covariance. Continuity of conditional Gaussian laws therefore gives a strictly positive limiting conditional probability. For $i=j$ the density goes to zero exponentially fast in $1/t$ because $b-a>0$. The event at $t=0$ has null boundary under the original $X$ law. Consequently
$$
 F(t)=F(0)+C_R(a,b)t+o(t),
$$
$$
 C_R(a,b)=\sum_{i\ne j} R_{ij}\varphi_{R_{ij}}(a,b)
 \Pr\bigl(a<X_l<b\ (l\ne i,j)\mid X_i=a,X_j=b\bigr)>0.
$$
This takes the derivative from the nonsingular side. It also gives an explicit coefficient of $\theta^2/2$.

For a single observation the overlap has mass $\delta$ at most
$$
 \Pr((\cos\theta-1)X+\sin\theta Z>b-a)
 \le \exp(-(b-a)^2/(4t)).
$$
Give the overlap to the left cells. Each right cell loses a known mass, totaling $\delta$. The middle now has exactly that much excess. Use disjoint measurable pieces of the middle of those exact masses to replenish the right cells, possible by atomlessness. The sum of the changed masses relative to the temporary cell indicators is $3\delta$ at most. A union bound over $m$ observations changes the score by at most $3m\delta=o(t)$. Rotations are strongly continuous on Gaussian $L^1$, for example by approximation by continuous bounded functions. Thus the repaired partition tends to the original and the strict gain survives. $\square$

The proof requires the left and right families to have distinct labels. It does not exclude arbitrary disconnected one-dimensional rules. At fixed $\rho$, the leading-order asymptotic in the many-sample theorem is compatible with strict loss at each finite $m$.

## 1a. The perpendicular replacement for even labels

Here only the two central cells change. Assume equicorrelation $0<\rho<1$ and $d\ge2$.

For even $k\ge4$ the two central slabs form $|x_1|\le h_0$ with $h_0=\Phi^{-1}(1/2+1/k)$. Condition on all samples falling in that strip. Replacing the sign of coordinate one by the sign of the independent second coordinate preserves each ordinary cell mass. For the new split, conditional sign unanimity equals the unconditional sign unanimity of an equicorrelated Gaussian vector.

Write the first coordinates as $Y_j=\sqrt\rho X+\sqrt{1-\rho}\,Z_j$ with independent standard normals. At $X=x$ let $p(x)=\Pr(Y_j>0\mid x)$, $q(x)=\Pr(|Y_j|\le h_0\mid x)$ and $p_0(x)=\Pr(Y_j>0\mid x, |Y_j|\le h_0)$. For $x>0$,
$$
 1/2<p_0(x)<p(x).
$$
Indeed, given $|Y_j|=u$ the positive-sign probability is $(1+\exp(-2\sqrt\rho\,xu/(1-\rho)))^{-1}$, strictly increasing in $u>0$. Truncation decreases its mean. By reflection the bias shrinks on the other side as well.

Let $F(p)=p^m+(1-p)^m$. The old conditional unanimity is
$$
 \frac{\mathbb E[q(X)^m F(p_0(X))]}{\mathbb E q(X)^m}
 <
 \frac{\mathbb E[q(X)^m F(p(X))]}{\mathbb E q(X)^m}
 \le \mathbb E F(p(X)).
$$
The strict inequality follows from strict increase in the absolute bias. The weak one is the opposite-monotonicity covariance inequality since $q$ decreases with $|X|$ while $F(p(X))$ increases. The right side is the new conditional unanimity. Multiply by the unchanged positive strip probability. This proves the claimed strict gain with all other labels retained, without a general convex-conditioning theorem.

## 2. A transition at correlations of order $m^{-2}$

The following analysis concerns the **limiting optimization** for three labels. Let $p=1/3$, $b_i=\int_{A_i}x\,d\gamma(x)$, $t_i=\|b_i\|^2$, and set
$$
 c=\frac{m^2\rho}{2p^2},\qquad \mathcal F_c(\mathcal A)=\sum_i e^{ct_i},\qquad
 V(c)=\sup_{\mathcal A}\mathcal F_c(\mathcal A)
$$
over balanced three-cell partitions in arbitrary finite dimension. Here $R$ is equicorrelated.

**Uniform reduction.** For $\rho\le1/2$ one has
$$
 3^m M(\mathcal A)=\mathcal F_c(\mathcal A)+O\big((c/m)e^{C c}\big)
$$
with absolute constants. In particular the error tends to zero if $c=o(\log m)$.

To prove this, condition on the common Gaussian $X$ in $Y_j=\sqrt\rho X+\sqrt{1-\rho}\,Z_j$. For one cell let $u=P(Y_j\in A\mid X)/p-1$ and $u_1=\sqrt\rho\, b_A\cdot X/p$. Hermite orthogonality and the Gaussian noise operator eigenvalues give $\|u-u_1\|_2\le\rho/p$ by summing degrees at least two. Indeed the coefficients of $\exp(v\cdot x-\|v\|^2/2)$ give the orthogonal Hermite basis by taking Gaussian inner products of two such exponentials. Completeness follows because a function orthogonal to all coefficients has zero entire Gaussian transform, hence zero Fourier transform after weighting by the Gaussian density. Conditional expectation replaces $v$ by $\sqrt\rho\,v$, so degrees at least two have operator norm at most $\rho$.

The function $u$ is centered and $O(\sqrt\rho)$-Lipschitz by differentiating the Gaussian kernel along unit vectors. Gaussian concentration gives $\|u\|_4=O(\sqrt\rho)$ and $\mathbb E e^{2mu}\le e^{O(c)}$, also for $u_1$. For clarity, if $f$ is centered and smooth with gradient bounded by $L$, Jensen first replaces $f(X)$ in the exponential moment by $f(X)-f(Z)$ for an independent copy $Z$. Write the difference as the integral of the derivative along $Z\cos t+X\sin t$ for $0\le t\le\pi/2$. Jensen in $t$ and independence of position and standard Gaussian velocity give
$\mathbb E e^{\lambda f(X)}\le e^{\pi^2\lambda^2 L^2/8}$. Integrating the two resulting tail bounds gives the fourth moment estimate. For $u\ge-1$,
$$
 0\le e^{mu}-(1+u)^m\le (em/2)u^2 e^{mu}.
$$
This follows by factoring a difference of powers and using Taylor's formula for $e^u$. Cauchy–Schwarz bounds the expected error by $O(m\rho)e^{O(c)}$. Use $|e^u-e^v|\le |u-v|(e^u+e^v)$ and the same estimate to replace $mu$ by $mu_1$. The Gaussian moment generating function gives $\mathbb E e^{mu_1}=e^{c\|b_A\|^2}$.

**There is a single transition.** Put $h=\Phi^{-1}(2/3)$, $H=\varphi(h)^2$ and $u_*=3/(8\pi)$. There exists $c_*\in[5/2,32)$ such that for $0<c<c_*$ the regular tripod uniquely maximizes $\mathcal F_c$ up to orthogonal transformations, extra coordinates, null sets and label permutations. It still maximizes at $c_*$ and strictly loses for every $c>c_*$. The argument here bounds the transition. The [classification](THREE_LABEL_GAUSSIAN_PHASE_TRANSITION.md) identifies every optimizer.

Here is a self-contained quantitative version of the three-vector width argument. The broader [propeller result](https://arxiv.org/abs/2610.32158) is relevant context. A halfspace maximizes any directional barycenter by thresholding, so $t_i\le H$. Let $S=\sum t_i$, $S_0=3u_*$. The vectors sum to zero. Write $l_i=\|b_j-b_k\|$ for the opposite side lengths. Then $l_i^2=2S-3t_i$ and
$$
 S\le\mathbb E\max_i b_i\cdot X=\frac{1}{2\sqrt{2\pi}}\sum_i l_i
 \le\sqrt{S S_0}.
$$
The middle identity follows since for three real numbers the sum of the three pairwise absolute differences is twice the range, and the expected maximum equals half the expected range. Equality at $S=S_0$ forces an equilateral triangle and assignment to the maximizing linear score almost everywhere. The tripod consists of three equal sectors in a plane, extended along its orthogonal complement. Integrating a sector along its bisector gives $\sqrt3/(2\sqrt{2\pi})$ for each barycenter length.

In fact with $K=(1+\sqrt2)^2$,
$$
 \sum_i(t_i-u_*)^2\le K u_*(S_0-S).
$$
Indeed $\sum(l_i-\sqrt S)^2\le6S(1-\sqrt{S/S_0})$ by the width inequality. Bound $l_i+\sqrt S$ by $(1+\sqrt2)\sqrt S$ and use
$$
 \sum(t_i-u_*)^2=\tfrac19\sum(l_i^2-S)^2+(S_0-S)^2/3.
$$
For $x=S/S_0\in[0,1]$ use $x^2/(1+\sqrt x)\le x/2$. Taylor expansion about $u_*$ now gives
$$
 \mathcal F_c-3e^{cu_*}\le
 -c e^{cu_*}(S_0-S)
 \left(1-\tfrac12 cK u_* e^{c(H-u_*)}\right).
$$
The bracket is positive through $5/2$, using $H\le1/(2\pi)$. For every nontripod the normalized difference $\sum_i e^{c(t_i-u_*)}-3$ is strictly convex, starts at zero and initially decreases. It has at most one positive zero, and if it crosses it stays positive. The infimum of all positive crossings gives the stated transition. It is below 32 since $2e^{32H}+1>3e^{32u_*}$ for the ordinary slabs. For instance $h<0.431$ follows by bounding the Gaussian integral from below with the alternating Taylor polynomial through degree six in the integration variable. This gives $H>0.1321$ and $u_*<0.1194$ using $3.14159<\pi<3.14160$ and the fifth-degree Taylor lower bound for $e^{-0.431^2}$. Now $2e^{32(H-u_*)}>3$ already by the fourth-degree Taylor lower bound. At the infimum no partition can strictly beat the tripod, by continuity.

## 3. The second term at large $c$

The variational problem has the asymptotic
$$
 V(c)=2e^{cH}+e^{2h^2}+o(1)\qquad(c\to\infty).
$$
The additive constant is approximately $1.44926$. Ordinary slabs give exactly $1$ in this position. In the joint regime $c\to\infty$, $c=o(\log m)$ the same formula holds for $3^m\sup M$. The absolute error in the reduction is essential here.

For a mass-$p$ cell $A$ with unit barycenter direction $v$ and matching halfspace $B=\{v\cdot x>h\}$ one has the exact deficit identity
$$
 \sqrt H-\|b_A\|=\int_{A\triangle B}|v\cdot x-h|\,d\gamma .
$$
Thus any cell approaching the cap approaches its matching halfspace in measure by a strip bound. Consider partitions scoring at least $2e^{cH}+1$, available from slabs. Order $t_1\ge t_2\ge t_3$. Necessarily $t_1,t_2\to H$, since $e^{ct_2}\ge e^{cH}/2$. Their halfspaces have vanishing intersection and hence their normal inner product tends to $-1$. As $b_3=-b_1-b_2$, we have $t_3=o(1)$.

Write $\eta=1+v_1\cdot v_2$. Comparing the two large contributions with the benchmark gives for $i=1,2$
$$
 1-e^{-c(H-t_i)}\le e^{-c(H-t_3)},\qquad H-t_i\le c^{-1}e^{-cH+o(c)} .
$$
For any fixed $\epsilon>0$, disjointness and the deficit identity bound the probability of both projections exceeding $h+\epsilon$ by $e^{-cH+o(c)}/\epsilon$. For two standard normals with correlation $-1+\eta$ and fixed $q>0$ the log probability of both exceeding $q$ is $-q^2/\eta+o(1/\eta)$ as $\eta\downarrow0$. The sum gives the upper bound. For the lower bound restrict their half-difference to absolute value below $\eta$ and their independent half-sum above $q+\eta$. It follows that $\limsup cH\eta\le(h+\epsilon)^2$, including the trivial case $\eta=0$. Sending $\epsilon$ to zero gives
$$
 c t_3=c(\|b_1\|-\|b_2\|)^2+2c\|b_1\|\|b_2\|\eta\le 2h^2+o(1).
$$
This proves the upper bound by the sequential criterion.

Conversely choose two halfspaces of mass $p$ in the plane with normal inner product $-1+\eta$, where $\eta=h^2/(cH+3\log c)$. The overlap $\delta$ is at most $e^{-h^2/\eta}=c^{-3}e^{-cH}$ by the sum bound. Repair it as in Section 1. The affected barycenter changes by $O(\delta\sqrt{\log(1/\delta)})$, by maximizing a directional first moment over sets of mass at most $2\delta$. Indeed for any unit direction the absolute projection on such a set integrates to at most $2\delta L+2\varphi(L)$ with $L=\sqrt{2\log(1/\delta)}$. The bound increases with $\delta$ near zero. Hence the two large terms cost $o(1)$ in total, and $ct_3=2cH\eta+o(1)\to 2h^2$. This attains the claimed second term. With $c>0$ fixed and $\eta\downarrow0$ the same repair costs $o(\eta)$ and gains $2cH\eta+o(\eta)$ in the third term, so slabs also fail to maximize $\mathcal F_c$ at every finite positive $c$.

**A stricter bound on the transition.** Let $c_{\rm slab}$ be the unique positive solution of $2e^{cH}+1=3e^{cu_*}$. Numerically it is about $30.93215$. At this value the tilted competitor strictly beats the common score. By continuity it still beats the tripod a little before that value, so $c_*<c_{\rm slab}$. In particular the crossing of the two obvious candidates is too late.

## Scope and reproducibility

The [three-label classification](THREE_LABEL_GAUSSIAN_PHASE_TRANSITION.md) locates $c_*$ between $29.660739599$ and $29.660739600$, identifies the displaced fan and gives the first correction in the transition window. The [finite-sample analysis](FINITE_THREE_LABEL_GAUSSIAN_TRANSITION.md) gives the first switch for large $m$ on bounded $c$ intervals. The sharp fixed-$\rho$ second term and the general finite-$m$ optimizer remain open. The weak-correlation limit and the fixed-$\rho$ statement have different normalizations. No claim about the full two-observation simplex conjecture follows.

The [numerical checks](check_gaussian_window.py) use CPython 3.12.3, SciPy 1.14.1 and NumPy 1.26.4 with assertions enabled. Run `python3 check_gaussian_window.py` here to reproduce the [diagnostics](gaussian_window_checks.txt). These test the crossing of two candidate scores, the rotation coefficient by quadrature and a two-sample Hermite expansion, and examples of the even-label replacement. The proofs use no floating-point comparisons.
