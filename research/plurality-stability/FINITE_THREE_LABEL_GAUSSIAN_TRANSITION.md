# The first finite-sample transition for three Gaussian labels

## 1. The switch and the shape

Let $Y_1,\ldots,Y_m$ be standard Gaussian vectors in $\mathbb R^d$, $d\ge2$, with $\operatorname{Cov}(Y_i,Y_j)=\rho I$ for $i\ne j$. Each of the three cells of a measurable partition has Gaussian mass $p=1/3$. Put
$$
 c=\frac{m^2\rho}{2p^2},\qquad
 J_m(c,f)=3^m\Pr\{\text{all observations receive the same label under } f\}.
$$
We identify a partition with the vector of its indicators. Uniqueness is up to orthogonal transformations, unused coordinates, permutations and null sets.

Use the constants $c_*,r_*,\lambda_*$ and the increasing stationary branch $r(c)$ of the [limiting classification](THREE_LABEL_GAUSSIAN_PHASE_TRANSITION.md). The tripod is the partition into three equal sectors centered at zero. The displaced fan $\mathcal A_{r(c)}$ has vertex $(0,r(c))$ and an upward ray, with the other rays determined by balance and reflection. In particular $r(c_*)=r_*$.

**Finite-sample conclusion.** Fix any $C>c_*$. For all sufficiently large integers $m$, simultaneously in every $d\ge2$, there is exactly one switch in $0<c\le C$. Its location is
$$
 c_m=c_*+\lambda_*/m+O(m^{-2}),\qquad
 \rho_m=\frac{2c_*}{9m^2}+\frac{2\lambda_*}{9m^3}+O(m^{-4}),
 \tag{1}
$$
where $29.660739599<c_*<29.660739600$ and $305.1838<\lambda_*<305.1841$.

| Parameter | All maximizing shapes |
|---|---|
| $0<c<c_m$ | The exact tripod |
| $c=c_m$ | The tripod and one reflection-symmetric curved partition |
| $c_m<c\le C$ | The curved partition alone at that parameter |

The two branches are distinct strict local maxima in Gaussian label distance modulo symmetries in the plane throughout a fixed neighborhood of $c_*$. Their optimal values cross transversely. The curved branch is specified uniquely by the balanced score equation in Section 2 near $\mathcal A_{r(c)}$. Its distance in Gaussian measure from that fan is $O(m^{-1})$. Section 7 gives the first displacement of the interfaces. On compact subarcs of either sloping ray the **bottom cell** bends out of convexity. Section 8 quantifies the advantage over partitions with convex cells. Section 9 sharpens (1) to $c_m=c_*+\lambda_*/m+\mu_*/m^2+o(m^{-2})$ with $3232.67<\mu_*<3232.71$.

The cutoff in $m$ is existential and can depend on $C$. These are statements about the **first** switch. Nothing here rules out other transitions when $c$ grows without bound with $m$.

**Inputs and method.** The limiting classification, including the directed interval comparisons in its Sections 3–5, is an internal computer-assisted input. We use its Sections 6–7 for the first correction, compactness and exact dimension reduction. The fixed-$\rho$ [many-observation theorem](../../results/gaussian-many-sample-agreement/README.md) concerns a different scale. [Heilman and Tarter, Theorems 1.9–1.10](https://arxiv.org/pdf/2011.05583) give dimension reduction and small-correlation simplex optimality for two observations. Their hypotheses alone give no threshold uniform in the number of observations. We adapt the idea of passing a difference of winners to a linear equation on their facets from [local Gaussian score rigidity](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md).

The difficulty is that compact convergence of the scores leaves room for changes arbitrarily far away. A tail difference might be the *entire* difference of two optimizers. The score at $x$ samples the partition near $\rho x$. Section 3 uses this contraction to propagate a local graph description to infinity. It gives an integrable bound even after dividing by the size of an arbitrarily small perturbation. Sections 4–5 then reduce uniqueness to the absence of an infinitesimal motion of the limiting fan other than rotation. This proof, including that tail argument, awaits independent review.

## 2. Scores with a finite limit

By the dimension theorem it suffices to classify global maximizers in the plane. We also use the relaxed planar problem with $0\le f_i\le1$, $\sum f_i=1$ and $\int f_i\,d\gamma=p$, where $\gamma$ is standard Gaussian measure. Put $s=\sqrt\rho$, $n=m-1$ and
$$
 T_s f(x)=\mathbb E f(sx+\sqrt{1-s^2}Z),\quad
 U_i=T_s f_i/p,\quad J_m=\sum_i\int U_i^m\,d\gamma,\quad
 L_i(x)=\frac{p}{m\rho}\left(T_s(U_i^n)(x)-T_s(U_i^n)(0)\right).
$$
Here $Z$ is standard normal in the plane. In a mass-preserving direction $h$, $D_f J_m[h]=2c\sum_i\int L_i h_i\,d\gamma$. An adjusted winner assigns only labels attaining a largest $L_i(x)-d_i$ almost everywhere, with $\sum d_i=0$. Every relaxed local maximizer in label distance is ordinary and an adjusted winner. Indeed strict convexity rules out a nontrivial balanced split in a fractional region, and testing small segments towards any relaxed competitor gives global linear optimality. The supporting-price argument is in Section 7 of the limiting classification.

Write
$$
 b_i=\int x f_i\,d\gamma,\quad E_i=e^{c|b_i|^2},\quad
 v_i=E_i b_i,\quad \ell_i(x)=v_i\cdot x,\qquad
 \mathcal F_c=\sum_i E_i.
$$
Fix $w(x)=e^{\epsilon |x|^2}$ with $0<\epsilon<1/16$, and use
$\|h\|_w=\sum_i\int w|h_i|\,d\gamma$. Constants below may depend on $C,\epsilon$. Uniformly for $0<c\le C$ as $m\to\infty$,
$$
 |L_i(x)-\ell_i(x)|\le K w(x)/m,\qquad
 |D_f(L_i-\ell_i)[h](x)|\le K w(x)\|h\|_w/m.
 \tag{2}
$$
These estimates hold also through two spatial derivatives. Directions have zero mass in each cell. The limiting site derivative is
$$
 B_i h_i^{(1)}=E_i(I+2c b_i b_i^\top) h_i^{(1)},\qquad
 h_i^{(1)}=\int y h_i(y)\,d\gamma(y).
$$
On compact positive $c$ intervals we also have $\partial_c J_m=\partial_c\mathcal F_c+O(m^{-1})$ uniformly in the fractions.

Here are details on the estimates. The Gaussian kernel relative to $\gamma$ in the plane is
$$
 K_s(x,z)=(1-s^2)^{-1}
 \exp\left(\frac{s x\cdot z-s^2(|x|^2+|z|^2)/2}{1-s^2}\right).
$$
For $|s|$ small its fixed-order derivatives in $s,x$ are bounded by $K_\eta e^{\eta(|x|^2+|z|^2)}$ for any prescribed $\eta>0$, by absorbing polynomial factors. Use $\eta$ smaller than $\epsilon$ and small enough for all products below. Thus $(K_s(x,z)-K_s(0,z))/s=x\cdot z+O(s e^{\eta(|x|^2+|z|^2)})$ and $(K_s(z,y)-1)/s$ has the analogous estimate. The constant subtraction in the latter uses balance. Set $\alpha_i=\sqrt{2c}\, b_i\cdot z$. Then
$$
 U_i=1+\alpha_i/m+O(s^2 e^{\eta |z|^2}),\qquad
 U_i^{m-j}=e^{\alpha_i}+O(m^{-1} e^{2\eta|z|^2+K(1+|z|)})
$$
for $j=0,1,2$ and large $m$. Indeed $|U_i-1|\le K s(1+|z|)$ by translating and changing scale in the Gaussian density. Compare the powers to those of $e^{\alpha_i/m}$ by factoring the difference. Their intermediate powers are bounded by $e^{K(1+|z|)}$. In the second estimate one may include a factor $\sqrt c$ in the error on $0<c\le C$, since $m s^2=O(c/m)$ and $|\alpha_i|/m=O(\sqrt c |z|/m)$.

In $L_i$ the outer kernel difference divided by $s$ has prefactor $p/(ms)=1/\sqrt{2c}$. Its integral against $e^{\alpha_i}$ gives $\ell_i$ to the stated error. For the derivative use both divided differences, with prefactor $n/m$ and power $U_i^{m-2}$. The limiting Gaussian second moment is $B_i$. These bounds prove (2), including spatial differentiation. Finally $m\partial_c U_i=\partial_c\alpha_i+O(m^{-1}e^{\eta |z|^2})$ away from $c=0$ by the same kernel expansion. Differentiating $J_m$ proves the assertion about the slope.

For any sequence of adjusted winners converging in measure to one of the limiting fans with $c\to c_0\in[0,C]$, the prices are bounded and converge to its normalized affine prices. Indeed every label wins in a fixed ball by its mass. Equation (2) bounds the price differences there and gives the limiting winner rule. Equality on each shared ray fixes the price differences. Convergence in measure here and below implies weighted convergence for bounded fractions by integrability of $w$.

## 3. A uniform estimate for small winning margins

Consider any such sequence of planar adjusted winners tending to a tripod or a displaced maximizing fan with $m\to\infty$. Write $g(x)$ for the largest adjusted score minus the second largest, counting ties. We prove that for all sufficiently late terms and every $\delta>0$,
$$
 \int_{|x|>R} w(x)\,1_{\{g(x)\le\delta w(x)\}}\,d\gamma(x)
 \le \delta\,o_R(1),\qquad R\to\infty ,
 \tag{3}
$$
uniformly in those terms. The estimate also holds for the limiting affine fans on a compact nondegenerate family, directly by slicing along each score difference.

We prove the following local property outside a fixed radius. In each ball $B(x,\sqrt{|x|})$ there is a fixed set of at most two labels containing every label whose adjusted score is within one unit of the maximum anywhere in the ball. If two labels are needed, at points of margin at most one their adjusted score difference $D$ in a suitable order satisfies
$$
 \partial_e D\ge a>0,\qquad
 |\partial_{e^\perp}D|\le L\partial_e D
 \tag{4}
$$
for a single unit vector $e$ for the ball, with uniform $a$ and $L\le1$. When only one label is needed there is no condition on derivatives. In particular inside the ball the partition agrees almost everywhere with the restriction of a binary Lipschitz graph of slope at most $L$, or is constant. Indeed along every segment with vertical increment greater than $L$ times the absolute horizontal increment, a zero of $D$ can only cross from negative to positive. Here vertical means direction $e$. Thus the union of open upward cones of this slope from the positive points misses the negative points, and fills the positive region inside the open ball. Its lower boundary is a global Lipschitz graph if both signs occur. Zeros have measure zero by (4).

The local property implies (3). Cover the exterior by unit squares and use the ball at the center of each. If $\delta\sup_{\rm square}w\le1$, slice the square along $e$. The part where $|D|\le\delta\sup w$ has length at most $2\delta\sup w/a$, since on this band the third label cannot win and the derivative is positive. For larger thresholds bound the whole area by $\delta\sup w$. The sum is bounded by a constant times $\delta$ times the tail of a summable Gaussian series with weights $(\sup w)^2$.

### The initial range

Put $t=\rho x$, $\sigma=\sqrt{1-\rho}$,
$$
 q_i(t)=\mathbb E f_i(t+\sigma Z),\qquad
 W_i(t)=\mathbb E q_i(t+s\sigma Z)^n .
$$
Thus $T_s(U_i^n)(x)=W_i(t)/p^n$. The derivatives of $q_i$ of each fixed order are uniformly bounded. On compact sets $q_i$ converges with derivatives to $q_i^0$, the probability of the limiting cell under a unit Gaussian translated by $t$. This follows by truncation of the translated kernels. Also
$$
 W_i(t)^{1/n}=q_i(t)+O(m^{-1/2})
 \tag{5}
$$
globally by the $L^n$ triangle inequality, the uniform Lipschitz bound and $\|Z\|_n=O(\sqrt n)$. The last bound follows by integrating the planar radial tail.

On any compact set $q_i^0$ is bounded below by a positive constant. There
$$
 \frac{\nabla_t\log W_i}{n}=\frac{\nabla q_i}{q_i}+o(1).
 \tag{6}
$$
Indeed $q_i(t+s\sigma Z)/q_i(t)\le 1+K|Z|/m$, so powers through $n$ are bounded by $e^{K|Z|}$. Restricting to $|Z|\le1$ gives a positive lower bound for the mean of the $n$th power of the ratio. Differentiate inside the expectation and use dominated convergence for the difference from the displayed quotient. At zero $W_i(0)/p^n\to E_i^0=e^{c_0|b_i^0|^2}$ by the estimates of Section 2, using $T_s$ at zero. Superscript zero denotes limiting data.

For each fixed $T$ we claim (4) with $L=1/4$ at all sufficiently large $|x|$ with $|\rho x|\le T$, for sufficiently late terms. If this fails take offending balls with $r=|x|\to\infty$, and pass to limits of $x/r$ and $\rho x$. The following comparisons are uniform in a ball because the relative variation of $x$ is $O(r^{-1/2})$. Prices remain bounded.

1. If $\rho x\to t_0\ne0$, the largest $q_i^0(t_0)$ exceeds $p$ and at most two labels attain it. Indeed the three probabilities cannot all equal $p$. Translation of a nondegenerate affine fan by a nonzero vector changes the winning probabilities. To see this, add the offsets $v_i^0\cdot t_0$ to its affine scores. The offset of the winner can only increase, and increases strictly on a positive-measure patch by moving one of the shared lines with unequal offsets. Thus its expectation changes. At a top pair tie $\nabla(q_i^0-q_j^0)$ is nonzero. Its component normal to their separating line is strictly positive toward $i$, by integrating the normal coordinate relative to that line and using equality of the masses under the translated law. By (5) any lower label drops out exponentially relative to the top, and the winning $W_i/p^n$ grows exponentially. Where the adjusted margin is at most one the top two $W$'s have ratio tending to one. By (6) the gradient of $D$ then points asymptotically in the fixed direction of $\nabla(q_i^0-q_j^0)$ with length tending to infinity. In fact the gradient of $L_i$ in $x$ is $(pn/m)(W_i/p^n)\nabla_t\log W_i/n$.
2. Suppose $\rho x\to0$ and $m\rho r\to\infty$. Integrate (6) along the segment from zero. The logarithms of $W_i(\rho x)/p^n$, divided by $m\rho r$, converge to $b_i^0\cdot u/p$ where $u=\lim x/r$. The largest is strictly positive, and at most two attain it since the moments sum to zero and span the plane. The same gradient argument now gives direction $b_i^0-b_j^0$.
3. If $m\rho r\to\tau\in(0,\infty)$, multiply the adjusted scores by $m\rho/p$. Their limits are
$$
 E_i^0\big(\exp(\tau b_i^0\cdot u/p)-1\big).
$$
The largest is positive and at least one is negative. The limiting gradient of an unscaled difference is the difference of the two vectors $E_i^0\exp(\tau b_i^0\cdot u/p)b_i^0$. It is nonzero by noncollinearity.
4. If $m\rho r\to0$, integration of the gradient along the segment gives the limits $v_i^0\cdot u$ for the adjusted scores divided by $r$. Again at most two are largest, and their gradient difference tends to $v_i^0-v_j^0\ne0$.

In each case a strict gap in the comparison removes the lower label from the whole ball even at tolerance one in the original scores. For the last two cases a uniform positive lower bound on lengths at potential ties follows also by observing that the two limiting multipliers of $b_i^0,b_j^0$ are at least one for top labels. This subsequence argument proves the claim, with some $a>0$. It includes sequences with $c_0=0$.

### Propagation to infinity

Take $T$ sufficiently large. We can use the initial property down to a fixed radius, and need it in particular at centers of radius $T$ and above. To avoid any dependence of that lower radius on $T$, first use the initial argument for $|\rho x|\le1$ and fix its lower radius. Then enlarge $T$ and use the same argument for $1\le|\rho x|\le T$, where the center radii necessarily tend to infinity.

Assume $r=|x|$, $R'=\rho r\ge T$, and the property already holds at center $t=\rho x$, with slope bound $L\le1$. In $B(t,\sqrt{R'})$ the labels therefore coincide with a constant or a global binary Lipschitz graph. For $y\in B(x,\sqrt r)$, $z=\rho y$ satisfies $|z-t|\le\sqrt\rho\sqrt{R'}$. On $B(t,\sqrt{R'}/2)$ the probabilities $q_i$ and their first derivatives differ from the corresponding constant or graph probabilities by at most $K e^{-bR'}$ for absolute $K,b>0$. This follows by integrating the Gaussian and its first derivative outside the larger ball. In the graph case the omitted label has this same small probability. Hence at $z$ one of the retained labels has probability at least $0.49$, for $T$ large. By (5) its $W_i(z)/p^n$ grows at least exponentially in $m$, and the omitted labels cannot come within one of winning. Where two labels are within one, both $q_i(z),q_j(z)$ lie in $[0.4,0.6]$ for large $m$.

For a global upper graph with height function $h$ the Gaussian probability is
$$
 Q(z)=\mathbb E\Phi((z_e-h(z_\perp+\sigma Z_1))/\sigma).
$$
Consequently $|\partial_\perp Q|\le L\partial_e Q$, by comparison under translations, and $\partial_e Q$ is bounded below by an absolute positive constant where $Q\in[0.3,0.7]$. Indeed the Lipschitz bound forces $|z_e-h(z_\perp)|$ bounded there by Gaussian tails, and restricting to $|Z_1|\le1$ gives the lower bound. The complementary probability has the reverse derivative.

To transfer this cone of gradients to $W_i$ use the **positive** weights $q_i(z+s\sigma Z)^{n-1}$ in $\nabla W_i/n$. At a near tie their mean is at least $0.35^{n-1}$ for large $m$, by restricting to $|Z|\le1$. Under the normalized weights the portion with $|s\sigma Z|>\sqrt{R'}/4$ is at most $K e^{-bR'}$ by the Gaussian tail and $s\le K/m$. The portion outside any fixed small neighborhood of zero shift is $o(1)$ uniformly, for the same reason. On the small neighborhood the graph derivative has the strict lower bound. Throughout the larger neighborhood its cone inequality holds up to $K e^{-bR'}$ for $q_i$, regardless of the size of the derivative. Averaging gives a positive lower bound in the vertical direction and cone slope at most $L+K'e^{-b'R'}$ for the normalized derivative, with absolute constants after increasing $T$. The other label gives the reversed cone. Subtraction preserves the bound. Converting to the actual gradient multiplies each normalized derivative by $(pn/m)p^{-n}\mathbb E q_i^{n-1}$, bounded below uniformly. This proves (4) on the new ball, with a uniform lower bound independent of the previous one.

Iterate from smaller radii, stopping as soon as the initial range applies. The successive error arguments $R'$ in reverse order start at least at $T$ and at least double at each step. Choose $T$ so the sum of slope losses is below $1/2$. This closes the induction and proves (3). The summable loss is important. A fixed small error per step would give no estimate at unrestricted radii.

## 4. Infinitesimal rigidity of a limiting winner

Fix a limiting maximizing fan at $c_0$ with vertices of the score triangle $v_i=E_i b_i$ and normalized prices $d_i$. At $c_0=0$ use the tripod maximizing $\sum|b_i|^2$. For the common ray $\Gamma_{ij}$ use Gaussian line measure $d\gamma_1^\partial=(2\pi)^{-1}e^{-|x|^2/2}\,d\mathcal H^1$. Consider putative moment and price variations $a_i,\eta_i$ with $\sum_i\eta_i=0$. Define
$$
 k_{ij}(x)=\frac{(B_i a_i-B_j a_j)\cdot x-\eta_i+\eta_j}{|v_i-v_j|}.
$$
We claim the only solutions of
$$
 \sum_{j\ne i}\int_{\Gamma_{ij}} (1,x)\, k_{ij}\,d\gamma_1^\partial=(0,a_i)
 \tag{7}
$$
come from simultaneous rotations. Fixing the direction of $b_1-b_2$ eliminates those as well.

Indeed perturb the affine sites and prices linearly by $B_i a_i$ and $\eta_i$. Their winning fan varies smoothly. On a facet the signed outward speed for cell $i$ is $k_{ij}$, by differentiating the tie. The vertex contributes no first-order mass. Thus (7) says the family is balanced to first order and its site vectors equal $e^{c_0|b_i|^2}b_i$ to first order using its own varying moments. One can correct the prices by $O(t^2)$ at perturbation parameter $t$ to give exact balance. The negative price derivative of the mass vector is the graph Laplacian with edge weights $\int_{\Gamma_{ij}}d\gamma_1^\partial/|v_i-v_j|$, invertible on the zero-sum subspace. Smoothness follows also by integrating over translated sectors in polar coordinates.

At the tripod, the derivative of the limiting objective divided by $2c_0$ on any balanced motion is the pairing of the site vectors with the moment derivatives, with $\sum|b_i|^2/2$ used at $c_0=0$. The actual affine sites of a fan pair to zero with every balanced moment derivative there, since that fan maximizes their linear assignment. Thus the corrected path has objective derivative $O(t^2)$. The Hessian modulo rotation is strictly negative by Section 4 of the limiting proof, since $c_0\le c_*<c_{\rm loc}$. The normalized Hessian remains strictly negative at zero by the same radial derivative formula after dividing by $2c$ and taking the limit. Hence only a rotation is possible.

For a displaced winner the necessary sine equations (1) of the limiting proof hold to first order. To see this directly, the facet Laplacian still sends the actual site columns to the moment columns. The proposed matrix $\operatorname{diag}(w)-ww^\top/\sum w_i$, $w_i=\exp(-c_0|b_i|^2)$, does so up to $O(t^2)$ by the first-order site identity. The site columns and the constant vector form a uniformly nonsingular basis. The Laplacian comparison and sine law therefore have errors $O(t^2)$.

Use radius $r$ and the signed orientation mass $u$ of Section 3 of that proof, after rotating the vertex to the upward axis. Reflection changes the sign of $u$. These are smooth local coordinates modulo rotation, with the angular inverse continued across zero. At $u=0$ the first equation of (2) there vanishes identically in $r$. Its derivative in $u$ after bringing both sides together is, up to sign,
$$
 r\left(2n_{\rm ang}/s_{\rm ang}-c_0\Delta\right),
 \tag{8}
$$
where $n_{\rm ang},s_{\rm ang},\Delta$ denote the continuous normalized quantities called $n,s,\Delta$ in that proof. This derivative cannot vanish at a maximizing fan. Here we specify the use of the [angular certificate](check_three_label_transition.py), since mere exclusion of asymmetric maximizers would not imply a nonsingular derivative.

If (8) vanished, positivity of $n_{\rm ang},s_{\rm ang}$ would force $\Delta>0$ and $c_0=2n_{\rm ang}/(s_{\rm ang}\Delta)$. The second equation of (2) there holds exactly at the symmetric fan. The score is at least the slab benchmark. These are precisely the incompatible tests in that certificate. For $r\le2$ every first mass cell of an accepted strip includes $u=0$. Its prefix averages enclose the endpoint derivatives as well, and the tests use weak lower bounds on $c_0$ followed by strict exclusion. For $r\ge2$ the same tail contradiction $c_0 l L S\ge C_{\rm ang}$ applies at zero orientation using the notation of the limiting proof. In particular $X=E\,\operatorname{sinc}(e)>0$ there because $1/g(0)>1/g(\beta)$. Thus $u'=0$. The remaining radial equation is $P-c_0 R=0$ in Section 4 there, with derivative $R c'(r)>0$ on the increasing branch. Hence $r'=0$ too. This proves the claim. If the moment variations vanish, (7) forces the price variations to vanish by the same Laplacian. Nonsingularity in a fixed rotation gauge persists in a neighborhood by continuity of this finite linear system.

## 5. From two nearby winners to one

Take two sequences of balanced planar adjusted winners $f,\tilde f$ at identical parameters converging to the same limiting winner, rotating them so that the direction of $b_1-b_2$ is fixed. Include the normalized prices $d,\tilde d$. Suppose
$$
 \delta=\|f-\tilde f\|_w+|d-\tilde d|>0.
$$
It tends to zero. Pass to limits $a_i,\eta_i$ of the moment and price differences divided by $\delta$. By (2) integrated along the segment between fractions, the adjusted score differences divided by $\delta$ converge in $C^1$ on compact sets to
$$
 (B_i a_i)\cdot x-\eta_i.
$$
Every changed point has margin for the first winner at most $K\delta w(x)$. By (3) the weighted changed mass outside a ball, divided by $\delta$, is uniformly small as the radius increases.

On a compact subarc of any limiting open facet, both pair contrasts converge in $C^1$ to the same affine contrast, whose normal derivative has magnitude $|v_i-v_j|$. The third label stays strictly below. Solving each tie along the normal and using the mean value theorem gives the difference of the two outward graph heights divided by $\delta$ converging uniformly to $k_{ij}$. Thus the signed indicator difference divided by $\delta$ converges against continuous compactly supported tests there to $k_{ij}d\gamma_1^\partial$ for label $i$, and the absolute difference has density $|k_{ij}|$. In a ball of radius $h$ about the vertex, changed mass is $O(h\delta)$ by slicing the three bands of width $K\delta$ in score, each with a normal derivative bounded below. Away from the rays on a compact set nothing changes for late terms. Together with the tail estimate this proves (7) by testing with $1,x$, and also gives convergence of the weighted absolute differences.

Section 4 now forces $a_i=\eta_i=0$ by the rotation gauge. The weighted absolute difference divided by $\delta$ tends to zero as well, contradicting the definition of $\delta$. This proves local uniqueness of balanced winners up to the stated symmetries for large $m$. In particular around each limiting winner there is a fixed neighborhood and parameter interval where at most one such orbit exists for all sufficiently large $m$. Otherwise take shrinking neighborhoods, parameters tending to the reference value and $m$ tending to infinity. The argument also works with a fixed labeling and small rotations after first aligning the limits.

We will use two quantitative consequences. Compare a finite winner to the limiting fan at the **same** $c$, using the smooth continuation of the increasing branch near $c_*$. Then
$$
 \|f-f^{\rm fan}\|_w+|d-d^{\rm fan}|=O(m^{-1}).
 \tag{9}
$$
Indeed, a ratio to $m^{-1}$ tending to infinity would allow the identical argument. By (2) the additional score error is $O(w/m)$, negligible after dividing by $\delta$. For parameters near $c_*$ this argument is uniform on a sufficiently small closed neighborhood along either continuous limiting branch. The homogeneous linear system stays injective in the gauge there, and the tail proof used only a nondegenerate balanced limiting fan with the site identity. Alternatively one can use the affine fan for the margin estimate in this comparison.

Secondly, at a balanced winner satisfying (9) the finite value differs from the value on its limiting fan at that $c$ by at most $O(m^{-2})$. Convexity bounds the gain above by the derivative at the winner applied to the difference. On changed points its adjusted winning advantage over the fan label is $O(w/m)$ by (2), (9) and the opposite fan ordering. The derivative at the fan gives the lower bound in the same way, using the finite score there and its $O(w/m)$ difference from the affine score. Price terms integrate to zero.

## 6. Existence and exactly one switch

The tripod itself is an adjusted winner for every $m\ge2$, $0<\rho<1$. Reflection exchanging two sectors pairs their points in the Gaussian kernel. On the halfplane of the first label its smoothed indicator exceeds the second, strictly in the interior, since the reflected kernel is smaller there. Raising to the power $n$ preserves the ordering and antisymmetry of the difference. Smoothing again gives the same order. Equal prices therefore work.

To obtain both local branches, fix small disjoint closed neighborhoods of the two orbits at $c_*$ in the relaxed planar problem. Use the sum of the $L^1$ distances to the indicators, minimized over rotations, reflections and permutations. Each distance to a fixed indicator tuple is affine on fractions, and convergence against the compact orbit of test indicators is uniform under weak $L^2$ convergence by a finite net. Hence the neighborhoods and their boundaries are weakly compact. At $c_*$ each contains exactly one limiting maximizing orbit, with a strict value gap on the boundary. The classification applies to fractions by its affine assignment argument. The gap persists for nearby parameters and for all large $m$ by uniform convergence. The latter follows from the power estimates of Section 2 for fractions. The finite objective attains a maximum in each neighborhood by compactness of $T_s$ in the fixed plane. Such maxima are interior, ordinary and adjusted winners.

Choose the neighborhoods inside the uniqueness neighborhoods of Section 5. For the limiting displaced branch itself, maximizers in its neighborhood for $c$ sufficiently close to $c_*$ are precisely the continuation $\mathcal A_{r(c)}$. Indeed any interior relaxed local maximum must maximize its tangent assignment by testing feasible segments, so is an affine fan near the reference fan. The first-order sine equations have nonsingular derivative in $(u,r)$ by Section 4. The implicit function theorem and the symmetric solution identify it. The identical central conclusion follows from the strictly negative fan Hessian. Thus finite constrained maxima converge to the indicated fans along every convergent parameter subsequence in a sufficiently small closed interval. Section 5 gives uniqueness and (9) there. Any other point of equal value locally would also be a constrained maximum. This gives strict local maximality modulo symmetries. The displaced winner is invariant under reflection exchanging the side labels after fixing $b_1-b_2$ horizontally. Indeed reflection across the vertical axis followed by this exchange preserves the gauge and the labeled limiting fan, so labeled uniqueness applies.

The constrained values are continuous in $c$ by compactness and joint continuity for each fixed $m$ (the Hermite multipliers vary continuously in operator norm). Their maximizing orbits are continuous as well, since weak convergence to an indicator gives convergence in measure. They have derivatives given by $\partial_c J_m$ at their maximizers. To verify this, bound a difference quotient by freezing each endpoint maximizer in turn and use continuity of the partial derivative, which follows from the differentiated kernel on compact positive parameter intervals. Each orbit gives the same partial derivative at every representative.

At $c_*$ the limiting slope difference, displaced minus centered, is strictly positive by the transverse crossing in the limiting classification. By Section 2 and compactness it stays bounded below by a positive constant on a sufficiently small fixed interval for all large $m$. The endpoint differences have opposite signs. Hence exactly one crossing occurs there. All global maximizers lie in these neighborhoods throughout a sufficiently small such interval by the same strict compactness gap on the complement of the interiors.

On closed subintervals of $(0,C]$ away from this interval every sequence of global winners converges along subsequences, modulo symmetries, to its classified limiting winner by uniform convergence and weak compactness. Section 5 excludes any second orbit, and below the switch identifies the exact tripod. If $c\to0$, use the [uniform weak-correlation reduction](GAUSSIAN_FINITE_AGREEMENT_AND_TRANSITION.md) to get $(J_m-3)/c=\sum_i |b_i|^2+O(c+1/m)$ on ordinary partitions. The limiting width inequality forces convergence to the tripod, including for weak limits of fractions. The same uniqueness argument applies. This proves the uniform quantifiers of Section 1.

Finally write $\Delta F(c),\Delta G(c)$ for the displaced minus centered differences of the two terms in equation (4) of the limiting classification evaluated on the smooth fan branches. The finite difference is
$$
 \Delta F(c)+m^{-1}\Delta G(c)+O(m^{-2})
$$
uniformly near $c_*$ by Section 5. Since $\Delta F(c_*)=0$ and $\Delta F'(c_*)>0$, its zero has expansion (1) with $\lambda_*=-\Delta G(c_*)/\Delta F'(c_*)$. The finite maximum has an upward derivative jump there. The crossover is therefore an exact finite-sample phenomenon for sufficiently large $m$.

## 7. The first displacement and the sign of the curvature

Here $c$ is on the displaced branch, including its continuation around $c_*$. Use horizontal $b_1-b_2$ with the first label on the right. All moment data without a finite-sample superscript refer to the fan at $c$, and $t_i=|b_i|^2$. Define
$$
 D_i=\int (xx^\top-I) f_i^{\rm fan}\,d\gamma,\quad
 \alpha_i=\sqrt{2c}\, b_i\cdot Z,\quad
 \beta_i=cp(Z^\top D_i Z-\operatorname{tr}D_i).
$$
The correction to the centered score at fixed fan is the quadratic polynomial
$$
 W_i^{[1]}(x)=
 \frac{x\cdot \mathbb E[Z e^{\alpha_i}(\beta_i-\alpha_i-\alpha_i^2/2)]}{\sqrt{2c}}
 +pc E_i(b_i\cdot x)^2 .
 \tag{10}
$$
In fact $L_i=\ell_i+m^{-1}W_i^{[1]}+o(m^{-1})$ in $C^2$ on compact sets at that fan. The expansion holds also with the moments of varying fractions on compact positive $c$ intervals. To check this, expand $U_i=1+\alpha_i/m+\beta_i/m^2+O(m^{-3}e^{\eta |Z|^2})$ by the kernel formula. Expanding $U_i^{m-1}$ gives first correction $e^{\alpha_i}(\beta_i-\alpha_i-\alpha_i^2/2)$. For integration one can first restrict to $|Z|\le\sqrt{K\log m}$, where the kernel derivatives in the Taylor remainder are bounded by polynomials in $|Z|$ using the explicit kernel and integrating against the bounded fractions. On the complement take $K$ large and use the exponential domination of Section 2. Finally the second-order term of $K_s(x,Z)-K_s(0,Z)$ is $s^2((x\cdot Z)^2-|x|^2)/2$. Its Gaussian integral against $e^{\alpha_i}$ gives the quadratic term in (10).

For a concrete prescription for the shape, solve (7) with $k_{ij}$ replaced by
$$
 k^{[1]}_{ij}(x)=
 \frac{(B_i a_i-B_j a_j)\cdot x-\eta_i+\eta_j+
        W_i^{[1]}(x)-W_j^{[1]}(x)}{|v_i-v_j|}.
 \tag{11}
$$
Keep $\sum\eta_i=0$ and the vertical component of $a_1-a_2$ zero. The solution exists and is unique. Indeed multiply the moment and price differences from (9) by $m$ and take a convergent subsequence. Equations (2), (10) and the graph comparison of Section 5 now give exactly this system. Section 4 gives uniqueness, so the entire sequence converges. This argument also applies along converging parameters, with the linear system evaluated at the limit. The integrals are one-dimensional Gaussian moments of polynomials on the three rays.

The signed outward height of cell $i$ relative to the limiting ray on any compact subarc of its interior is $k^{[1]}_{ij}/m+o(m^{-1})$ in $C^2$ by the normal tie equation. The three ties meet locally at a unique vertex by the nonsingular pair of limiting contrast gradients. On compact interior portions of the upper ray the shared boundary stays on the vertical axis by reflection.

On the right sloping ray use the notation of Section 4 of the limiting proof, writing $S=\sin\beta$, $C_\beta=-\cos\beta$ for its angular constants. Let $\tau=(S,-C_\beta)$ be the unit tangent and $\nu=(C_\beta,S)$ the normal pointing into the right cell. Write $i$ for right and $j$ for bottom. Along the tie,
$$
 H=v_i\cdot\tau=v_j\cdot\tau>0
$$
since $b_j=(0,-2B)$ with $B>0$. Also $E_i>E_j$ because $T>Q$. If the graph over the ray in direction $\nu$ has height $h_m$, (10)–(11) give
$$
 m h_m''\ \longrightarrow\
 \frac{2pc H^2}{|v_i-v_j|}
 \left(\frac1{E_j}-\frac1{E_i}\right)>0 .
 \tag{12}
$$
The first-order moment and price changes affect only the constant and linear terms. The bottom cell is locally below this strictly convex graph. Two points just below it can have their midpoint strictly above it, and this persists on small open sets. Thus even a change on null sets cannot make the bottom cell convex.

## 8. The score gained by bending

For fixed $c>c_*$, the normalized advantage of the exact maximum over the **supremum with all three cells convex** is $\Theta(m^{-2})$. The same order holds for $c=c_*+\lambda/m+o(m^{-1})$ with fixed $\lambda>\lambda_*$. In probability units the order is $3^{-m}m^{-2}$. The upper bound follows from (9) and the value comparison in Section 5 by testing the displaced fan.

For the lower bound first reduce any convex triple to the plane. Choose three pairwise separating forms with cyclic signs as in Section 8 of the limiting proof. The cells are the intersections of the corresponding halfspaces modulo null sets. The affine image must miss both open orthants with constant sign, so the three normals span at most a plane. Thus the partition uses at most two coordinates. In rank two it is a fan, possibly with a halfplane cell, and in rank one it consists of slabs.

Suppose along a subsequence some convex triples come within $o(m^{-2})$ of the optimum. By the limiting classification and the first-order selection at $\lambda>\lambda_*$ they converge modulo symmetries to the displaced fan. The straight interfaces converge on its compact open subarcs. Indeed take convergent subsequences of the separating unit normals and offsets, the latter bounded by the positive masses on both sides. A limiting separator has to contain the entire shared ray of the corresponding limiting pair, fixing its line and orientation. The third cell is absent on a fixed neighborhood of a short interior segment.

On such a sloping segment of the competing straight interface evaluate its own finite contrast $L_i-L_j$. In arclength its second derivative multiplied by $m$ tends uniformly to
$$
 2pc H^2(1/E_i-1/E_j)<0
$$
at the limiting parameters, by (10) for varying cells. In particular no rate of convergence of the straight lines is required. On an interval of fixed length this forces a difference of at least $a/m$ between the average contrast on a central subinterval and the average on two equally weighted symmetric translates, for a fixed $a>0$. This follows by integrating the second derivative twice.

Transfer a mass $\delta=b/m$ from the bottom cell to the side cell along the central subinterval, and the same mass back along the two translates, half on each. Use strips with uniform Gaussian mass per unit arclength, by choosing the normal thickness at each point. The Gaussian density is bounded below on this compact patch, so the thickness is $O(\delta)$. The spatial first derivatives of the scores are uniformly bounded there by (2). Consequently the derivative of $J_m$ applied to this balanced change is at least
$$
 2c\delta(a/m-K\delta).
$$
Choose $b>0$ small and fixed. Convexity of the functional in fractions makes this a lower bound for the actual gain, contradicting the assumed deficit. This proves the claimed order and isolates a gain that cannot be obtained by moving only the vertex and the three straight rays.

## 9. Resolving the next scale

The first displacement also determines the next coefficient of the actual switch. We obtain
$$
 c_m=c_*+\frac{\lambda_*}{m}+\frac{\mu_*}{m^2}+o(m^{-2}),
 \qquad 3232.67<\mu_*<3232.71.
 \tag{13}
$$
In particular at $c=c_*+\lambda_*/m$ the tripod still wins strictly for large $m$. Comparing the two *fixed* coexistence fans instead would give a coefficient between $3293.38$ and $3293.42$. The difference measures the benefit of both moving and bending the interfaces.

### Second term at a fixed shape

Throughout the coefficient calculations below evaluate moment expressions at $c=c_*$, and write $\lambda=\lambda_*$. For one cell of a fixed fan suppress subscripts. Use $t=|b|^2$, $u=2ct$, $D$ from Section 7 and
$$
 M=c(pD-bb^\top),\quad g=2c\, b^\top M b-ct,\quad
 H_3=\int_A ((b\cdot x)^3-3t(b\cdot x))\,d\gamma .
$$
Here $g$ is the per-cell first correction divided by $E=e^{ct}$. The second correction in the same units at fixed $c$ is
$$
 z=\frac{(2c)^3 p^2}{6}H_3
 -(u+2)2c^2p\, b^\top D b+\frac{u^3}{3}+u^2
 +\frac{g^2}{2}+\operatorname{tr}(M^2)+4c|M b|^2 .
 \tag{14}
$$

To see this, expand $U=1+\alpha/m+\beta/m^2+\chi/m^3+\cdots$ as in Section 7, with $\chi$ the cubic Hermite term. The order $m^{-2}$ coefficient of $U^m/e^\alpha$ is
$$
 \chi-\alpha\beta+\alpha^3/3+(\beta-\alpha^2/2)^2/2.
$$
This expansion integrates with error $o(m^{-2})$ uniformly for $c$ near $c_*$ by the same logarithmic cutoff as in Section 7, taking one more Taylor order in the kernel. The coefficient is averaged under a normal shifted by $a=\sqrt{2c}\,b$. The generating function of the Hermite polynomials gives the shifted mean of $\chi$ as $(2c)^3p^2H_3/6$. Indeed the degree-three kernel coefficient averaged at shift $a$ is $((a\cdot x)^3-3|a|^2 a\cdot x)/6$, with the additional factor $(p\sqrt{2c})^3/p$ from the smoothing and normalization. The shifted mean of $\alpha\beta$ is $(u+2)2c^2p\, b^\top D b$ by Gaussian integration by parts. The shifted $\alpha$ has mean and variance $u$. Finally $\beta-\alpha^2/2=Z^\top M Z-cp\operatorname{tr}D$ has shifted mean $g$ and variance $2\operatorname{tr}(M^2)+8c|M b|^2$. These give (14).

At parameter $c_*+\lambda/m+\mu/m^2$ the fixed-shape second coefficient, apart from $\mu\partial_c\mathcal F_c$, is therefore
$$
 K(f)=\sum_i E_i\left[z_i+\lambda(t_i g_i+2g_i/c+t_i)+\lambda^2 t_i^2/2\right].
 \tag{15}
$$
This uses $\partial_c g_i=2g_i/c+t_i$ at fixed moments.

### Gain of the moving branch

Compare the displaced winner $f_m$ at this parameter with the **fixed** displaced fan $f_*=\mathcal A_{r_*}$ at coexistence. Bounded $\mu$ suffices. In (11) replace $W_i^{[1]}$ by
$$
 P_i(x)= W_i^{[1]}(x)+\lambda t_i v_i\cdot x.
$$
This is the parameter derivative contribution to the score. In the notation of (14), Gaussian integration by parts in (10) gives
$$
 P_i(x)=E_i\left[((g_i-u_i-1+\lambda t_i)b_i+2M_i b_i)\cdot x
                 +pc(b_i\cdot x)^2\right].
$$
Write $k_{ij}$ for the resulting outward height coefficient and $a_i$ for the moment coefficient relative to $f_*$. This system follows from the same argument as Section 7 since the smooth limiting fan moves by $O(m^{-1})$. The coefficient of the normalized gain over $f_*$ is
$$
 \mathcal B=c\sum_{i<j}\int_{\Gamma_{ij}} k_{ij}(P_i-P_j)\,d\gamma_1^\partial .
 \tag{16}
$$

For details, apply the derivative at $f_m$ to $f_m-f_*$. After multiplying by $m^2$, its limit is $c\sum_{i<j}|v_i-v_j|\int k_{ij}^2\,d\gamma_1^\partial$. On a compact open facet the final contrast grows linearly from zero at the new interface, so its integral between the two graphs contributes one half the gradient length times the squared height, before multiplication by $2c$. The vertex ball contributes $O(h)$ after rescaling, by the band estimate in Section 5. Outside a large ball the advantage is $O(w/m)$ on the changed set, whose weighted mass is $o_R(1)/m$ by (3). These estimates justify the full limit. Taylor expansion backwards from $f_m$ subtracts $c\sum_i a_i^\top B_i a_i$ at this order, by integrating the derivative estimate (2) on the segment. Multiply (11) with the modified forcing by $k_{ij}$ and sum. The price terms vanish by balance and the site terms cancel this subtraction by (7), giving (16). At the center there is no moving-branch gain.

### Evaluation by ray moments

On the inclined right ray write $x=x_0+v\tau$, $v\ge0$, with $x_0=(0,r_*)$, and abbreviate $C_\beta$ to $C_b$. Let $I_j$ be the Gaussian line integral of $v^j$. Then $I_0=F$, $I_1=g_{\rm ray}$ in the notation of Section 4 of the limiting proof, and
$$
 I_j=r_* C_b I_{j-1}+(j-1)I_{j-2},\qquad j\ge2.
$$
On the vertical ray the analogous initial values are $l,\kappa-r_*l$ and the recurrence multiplier is $-r_*$. These formulas follow by integration by parts. For (14) the cubic integral is the sum over incident rays of the line integrals of
$(b\cdot n_{\rm in})((b\cdot x)^2-t)$, by the Gaussian divergence formula with inward normal $n_{\rm in}$. The second moment matrices are those from Section 6 of the limiting proof with the bottom matrix fixed by zero sum and reflection.

By symmetry the vertical interface has zero speed. Write $i$ for right and $j$ for bottom, and set $P_i-P_j=\mathrm{constant}+L v+Q v^2$ on the inclined ray. Put
$$
 V=I_2-I_1^2/I_0,\quad W=I_3-I_1 I_2/I_0,\quad U=I_4-I_2^2/I_0,
 \quad d=|v_i-v_j|,\quad
 A=\tau\cdot(B_i\tau-B_j(0,2C_b)^\top).
$$
Since $\int k_{ij}=0$, the moment changes are $a_i=J\tau$ and $a_j=J(0,2C_b)$ with $J=\int v k_{ij}$. Centering the polynomial in (11) and integrating against $v$ gives
$$
 J=\frac{L V+Q W}{d-A V},\qquad
 \mathcal B=2c\left[L J+Q\frac{(L+A J)W+Q U}{d}\right].
$$
The denominator is strictly positive in the interval calculation. The checker gives $52.740<\mathcal B<52.742$ and $0.21608104<-2Q/d<0.21608106$ for the limiting curvature coefficient (12).

Finally set $f_0=\mathcal A_0$ and $D_*=\partial_c(\mathcal F_c(f_*)-\mathcal F_c(f_0))|_{c_*}>0$. The constant and first coefficients cancel. Equation (1) ensures that $m^2(c_m-c_*-\lambda_*/m)$ is bounded. Applying the expansion to each converging subsequence at the crossing gives the same limit
$$
 \mu_*=\frac{K(f_0)-K(f_*)-\mathcal B}{D_*}.
$$
This proves (13). At $c=c_*+\lambda_*/m+\mu/m^2+o(m^{-2})$, fixed $\mu<\mu_*$ selects the tripod and fixed $\mu>\mu_*$ selects the curved branch. At equality the exact switch criterion still applies, but this expansion alone does not select a branch.

## Scope of verification

The analytical steps here use the [limiting proof](THREE_LABEL_GAUSSIAN_PHASE_TRANSITION.md) and its [directed comparisons](three_label_transition_checks.txt). In particular Section 4 needs the strict tests on the first angular cells, and Sections 1 and 6 use the crossing and correction enclosures. The [finite-sample checker](check_finite_three_label_transition.py) reuses the [limiting checker](check_three_label_transition.py) for the crossing box and evaluates the formulas of Section 9. The [output](finite_three_label_transition_checks.txt) records its enclosures.

Run `python3 check_three_label_transition.py` followed by `python3 check_finite_three_label_transition.py` here with assertions enabled, CPython 3.12.3, python-flint 0.8.0 and FLINT 3.3.1. The default precision is 220 bits. A second internal evaluation of the new coefficient at 300 bits gave the same enclosures. Reversing the bottom flux sign in a negative control failed the fixed-shape comparison. There is no numerical extrapolation in the passage to finite $m$. The computation does not certify the analytic estimates or supply an effective starting sample size. An explicit cutoff, a phase diagram for unbounded $c$, and independent verification of the arguments remain separate tasks.
