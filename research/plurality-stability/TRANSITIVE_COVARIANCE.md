# Transitive label actions and Gaussian score covariance

Fix $0<r<1$. A group acts transitively on $k$ labels and orthogonally
on a finite dimensional real space $H$. For standard Gaussian $W$ in
$H$, let $f(W)$ be an equivariant measurable probability vector. Use
$S(f)=\sum_i\langle f_i,T_rf_i\rangle$ for Gaussian noise stability
and $s=s_k(r)$ for that of the independent normal winner. Put
\[
 d=\bar\Phi^{-1}(1/k),\quad \sigma=\sqrt{1-r^2},\quad
 \alpha=(1+r)^{-1},\quad \beta=r\alpha,\quad G_0=\Gamma(\alpha),
 \quad w(x)=\bar\Phi((d-rx)/\sigma).
\]
Here $\Phi,\bar\Phi,\phi$ are the standard normal cdf, upper tail
and density. A fitted family is a maximizer of
\[
 \mathbb E\sum_i f_i w(T_i),\qquad
 T_i=\langle a_i,W\rangle+N_0/\sqrt{k},\qquad
 \sum_i a_i=0,\quad |a_i|^2=1-1/k,\quad a_{gi}=g a_i .             \tag{F}
\]
The common standard normal $N_0$ is independent. The finite dimensional
parameter set, when nonempty, is a sphere of intertwining maps in the
Hilbert–Schmidt norm, by transitivity. The covariance $R$ of $T$ has
row sums one.

**TC.** For each fixed finite $B$, for all sufficiently large $k$
depending only on $B,r$, if some fit satisfies
\[
                 \max_{i\ne j} d^2 |R_{ij}|\le B,                 \tag{W}
\]
then $S(f)\le s$. Equality holds only for an intertwining simplex
winner. The statement allows arbitrary orthogonal input actions and
fractional rules. There is no lower eigenvalue hypothesis.

More precisely, any sequence of violations or nonsimplex ties at
unbounded counts eventually admits fits. For **every** choice of
them, $d^2\max_{i\ne j}|R_{ij}|\to\infty$ while the root mean square
of the scaled off-diagonal entries tends to zero. Thus possible
exceptions to [Lu, Question 40.4](https://arxiv.org/pdf/2612.31389)
must have a vanishing fraction of large entries in each row.
[The cluster comparison](TRANSITIVE_CLUSTERS.md) strengthens this
restriction to a polynomial lower bound on the number of exceptions
per row at each fixed cutoff, with vanishing scaled moments of every
fixed positive order. [The paired case](PAIRED_SIMPLEX.md)
gives a sharp calculation for one pattern.

The proof first evaluates the cost of the covariance itself. We then
compare the rule with its fitted winner. Two uniformity issues are
important. At a tie, the rule can depend heavily on the particular
competitor, even when its label orbit is a singleton under the winner's
stabilizer. We estimate the smoothed test **on average** by a tensor
power estimate. Also the true conditional winning probabilities need
not be ordered by the fitted scores. We replace their noise covariance
by the identity and bound the error relative to the covariance cost.

## A covariance comparison for Gaussian winners

Use the notation $k,d,r,\alpha,\beta,\sigma,G_0,s$ of
[the two-block argument](TWO_BLOCK_SIMPLEX.md). Let $R=I+E$ be a
positive semidefinite correlation matrix with $E\mathbf 1=0$. Set
\[
 z_{ij}=d^2E_{ij},\qquad \eta^2=k^{-2}\sum_{i,j} z_{ij}^2 .
\]
Assume that $|z_{ij}|\le B$ for a fixed $B$, and that
$k^{-1}\sum_j z_{ij}^2=\eta^2$ for every $i$. The last condition holds
under transitivity. For two jointly Gaussian columns with covariances
$R,R$ and cross-covariance $rR$, let $S(R)$ be the probability that
the largest coordinates have the same index.

**Covariance comparison.** Uniformly as $k\to\infty$ and $\eta\to0$,
\[
 1-\frac{S(R)}s=
 \frac{r\alpha^2}{k^2}\sum_{i\ne j}
 \left(e^{z_{ij}}-1-\frac{e^{rz_{ij}}-1}{r}\right)+o(\eta^2).
 \tag{C1}
\]
The error vanishes when $\eta=0$. The summand has derivative
$e^z-e^{rz}$ and quadratic coefficient $(1-r)/2$ at zero, so it
dominates $c_{B,r}z^2$ on the whole interval. In particular every
nonzero deviation in this regime gives a strict loss. As
$\max|z_{ij}|\to0$ the relative loss is
$(\alpha^2r(1-r)/2+o(1))\eta^2$. No lower bound on the positive
eigenvalues of $R$ is required.

The reason for the two exponentials is that two scores competing in
one column have correlation $E_{ij}$, while scores in opposite columns
have correlation $rE_{ij}$. At extreme heights, linearizing these
exponentials separately would lose contributions from sparse pairs.

### Finite Gaussian constraints

We give a version allowing several noisy copies. Fix a positive
definite correlation matrix $\Sigma$ of fixed order $m$. Let Gaussian
rows have covariance $\Sigma$ within a row and $E_{ij}H$ between
distinct rows, with $H$ symmetric and bounded in norm, assuming the
whole covariance is positive semidefinite. The bounds are uniform over
these choices of $H$. For example take a first column $X$ of covariance
$R$ and further columns $rX+\sigma N^a$, with independent noises
$N^a$ of covariance $I+t_aE$, $0\le t_a\le1$, independent of $X$.
Then $H$ agrees with $\Sigma$ except that the noisy diagonal entries
are $r^2+\sigma^2 t_a$.

Pin a bounded number of coordinates at heights $d+u_{ia}/d$, with
$A_i$ the nonempty set of columns pinned in row $i$ and $P$ the set
of such rows. Write
\[
 b_A=\Sigma_{AA}^{-1}\mathbf1,\quad \kappa_A=\mathbf1^\top b_A,
 \qquad
 p_A=(2\pi d^2)^{-|A|/2}(\det\Sigma_{AA})^{-1/2}
                         e^{-d^2\kappa_A/2}.
\]
On compact sets of heights $u_{ia}$, the joint density of these pins
in the scaled variables is
\[
 (1+o(1))\left(\prod_{i\in P}p_{A_i}e^{-b_{A_i}^{\top}u_i}\right)
 \exp\left(\sum_{\substack{i<j\\i,j\in P}}
 z_{ij} b_{A_i}^{\top}H_{A_i A_j} b_{A_j}\right).
 \tag{C2}
\]
Indeed the pin covariance differs by $O(d^{-2})$ from the direct sum
of its diagonal blocks. The determinant ratio tends to one and the
first-order inverse expansion has remainder $O(d^{-4})$, contributing
$O(d^{-2})$ to the quadratic exponent. On $|u_{ia}|\le Kd^2$ the
density is bounded by $C_K$ times the exact product of the separate
row densities, by the same inverse comparison.

Impose upper bounds $d+v_a/d$ in each column on all but a bounded
number of the completely unpinned rows. Conditionally on the pins,
for bounded $u,v$ their joint survival probability tends uniformly to
\[
                  \exp\left(-\sum_a e^{-v_a}\right).             \tag{C3}
\]
Here and below survival means satisfaction of all the upper bounds.
In fact standardization changes the scaled thresholds in row $l$ by
$O(\sum_{i\in P}|z_{li}|+d^{-2})$, using the conditional Gaussian
mean and the $O(d^{-4})$ variance change. These shifts cost
$O(\eta+d^{-2})$ in probability by the union bound,
$\phi(d)/d=O(k^{-1})$ and the row square bound. The standardized
cross-row correlations are $O((|z_{lj}|+d^{-2})/d^2)$ and within-row
correlation changes are $O(d^{-4})$. Interpolate linearly to independent
rows of covariance $\Sigma$. For each changing off-diagonal entry the
absolute partial derivative of a Gaussian rectangle probability is
at most the corresponding two-coordinate density at the boundaries.
This follows by differentiating the Gaussian density in that entry,
which gives its mixed spatial derivative, then integrating twice.
One can interpolate from the nonsingular end and take a limit by
continuity, since marginal boundaries are null. Cross-row densities
are $O(\phi(d)^2)$, so their total cost is $O(\eta+d^{-2})$.
Within-row densities are at most $k^{-2/(1+\rho)+o(1)}$ for some
fixed $0<\rho<1$ larger than every off-diagonal entry of $\Sigma$,
so their total cost vanishes. For independent rows the result follows
from Mills' ratio and the $o(k^{-1})$ probability of simultaneous
exceedances in a row, by bounding the tail of the sum. This proves
(C3). Additional bounds at compact heights on unpinned partners
$a\notin A_i$ of pinned rows do not change (C3) if
$\Sigma_{aA_i}b_{A_i}<1$ for each such partner. Indeed their
conditional means are $d\Sigma_{aA_i}b_{A_i}+O(d^{-1})$.

We will use the following uniform tail bound. For
$|u_{ia}|,|v_a|\le Kd^2$, put $w=\max(0,\max_a(-v_a))$. The survival
probability on the completely unpinned rows is at most
\[
                            C_K e^{-c_K w^2}.                    \tag{C4}
\]
Use just a most restrictive column when $w>0$. Standardized thresholds
are at most $d-w/d+C_K/d$ and correlations at most $h=C/d^2$, where
$C$ is fixed and positive. The preceding rectangle derivative is
nonnegative, so increasing these correlations to $h$ gives an upper
bound. Realize the new normals as $\sqrt h Z+\sqrt{1-h}Z_l$ with
independent standard normals. Outside an event of probability at most
$\exp(-w^2/(32C))$, $Z\ge-w/(4d\sqrt h)$ and the independent thresholds
are at most $d-\min(w,d^2)/(2d)+C_K'/d$. By Mills' bounds the
probability that all $k-O(1)$ independent normals pass is at most
$\exp(-c_K'\exp(\min(w,d^2)/4))$. This gives (C4) since $w\le Kd^2$.

The same estimates hold if only some columns have upper bounds.
After conditioning on the pins, marginalize the unconstrained
coordinates. In (C3) sum only over constrained columns, and take
the most restrictive of those columns for (C4).

### Differentiating along the covariance segment

Take $m=2$, $\Sigma=\left(\begin{smallmatrix}1&r\\r&1\end{smallmatrix}\right)$
and $H=t\Sigma$, $0\le t<1$. Write $F_t(x)$ for agreement divided by
$s$ when entry $(i,a)$ is translated by $x_{ia}/d$.
Set $L(t)=F_t(0)$ and
\[
 D_{ij}=\sum_{a,b=1}^2\Sigma_{ab}\partial_{x_{ia}}\partial_{x_{jb}}.
\]
Gaussian density differentiation, now transferring the spatial
derivatives to the mean variables, gives
\[
 L''(t)=\sum_{i<j,\ l<n}z_{ij}z_{ln}\,D_{ij}D_{ln} F_t(0).
 \tag{C5}
\]
The covariance is positive definite for $t<1$, so these differentiations
are valid against a bounded function by the integrable differentiated
densities locally in $t$. The first derivative is zero at zero because
$D_{ij}F_0(0)$ is independent of the edge and $\sum z_{ij}=0$.

Here is the limiting formula for a monomial of four derivatives in
(C5). Let $D$ denote the set of its distinct row indices, $q=|D|$.
For a specified common winner $p$, set $b=|D\setminus\{p\}|$. Multiply
this winner's contribution to the differentiated $F_t(0)$ by $k^{1+b}$.
It is, up to uniform $o(1)$, the following expectation. Let $Z_1,Z_2$
be independent gamma variables of shape $\alpha$ and rate one.

* For each derivative in row $p$ take a factor $\alpha$.
* For each $i\in D\setminus\{p\}$ take a single factor $-Z_{a_i}$ if
  all derivatives there are in column $a_i$, and zero otherwise.
* Multiply the product by
  \[
    \exp\left(t\sum_{i\in D\setminus\{p\}}z_{pi}
          +t\sum_{\substack{i<j\\i,j\in D\setminus\{p\}}}
                   \Sigma_{a_i a_j}z_{ij}\right).                \tag{C6}
  \]

To prove this formula, integrate over the shifted winning heights
$d+v_a/d$, pinning the two unshifted entries of row $p$ at
$d+(v_a-x_{pa})/d$. All other entries have upper bounds
$d+(v_a-x_{ia})/d$. First differentiate once in each nonwinning
row of $D$. This pins that scalar at its upper bound with a minus
sign, since pin densities already include the scaled Jacobian.
Each further derivative either differentiates the current pin density
or differentiates the remaining conditional rectangle. In the latter
case it pins one more scalar, with coefficient the derivative of its
scaled threshold after subtracting the conditional mean. Indeed the
conditional covariance does not depend on the pinned values, and
conditioning successively gives the joint pin density in the original
coordinates. All regression coefficients are bounded by the finite
covariance inverse estimate, and for a newly pinned row outside
$D\cup\{p\}$ the coefficient is $O(d^{-2})$.

On compact heights an extra such row costs $O(k^{-1})$ in scaled
density by (C2) before summing its at most $k$ choices, so its
$O(d^{-2})$ coefficient makes the term negligible. Pinning both
entries in a nonwinning row costs $O(p_{\{1,2\}})=o(1/k)$.
Consequently only density derivatives in previously pinned coordinates
survive. Each negative scaled derivative of the log density tends to
the corresponding entry of $b_A$, and all higher log derivatives
tend to zero, by the inverse estimate. Thus repeated derivatives of
a single nonwinning pin give factors one, and derivatives of the winner
give $\alpha$. For a mixed nonwinning row the second distinct
coordinate must be pinned, so its contribution vanishes. The surviving
pin factors are given by (C2), with
\[
 k p_{\{a\}}\to1,\qquad k p_{\{1,2\}}/s\to G_0^{-2},
 \qquad b_{\{1,2\}}=(\alpha,\alpha)^\top.
\]
These follow from Mills' ratio and $s\sim e^{\beta d^2}G_0^2/(k\sigma)$.
They give (C6), while (C3) applies since the only unpinned partners
have regression coefficient $r<1$. Changing variables $Z_a=e^{-v_a}$
in the resulting measure
$G_0^{-2}\exp(-\alpha(v_1+v_2)-e^{-v_1}-e^{-v_2})\,dv_1\,dv_2$
gives the claimed expectation.

For domination, outside $|v_1|+|v_2|\le Kd^2$ the normalized integrands
including all sums over extra pins are bounded by
$k^C\exp(-c\sum_a(d+v_a/d)^2)$. This uses the bounded finite inverse,
the two winner pins and at most polynomial factors from differentiating
a finite density. A sufficiently large fixed $K$ makes the integral
there $o(1)$. Inside the box the differentiated density multipliers
are bounded. By the product comparison after (C2) and the separate
Gaussian densities, the winner costs at most
$C_K(s/k)\exp(-\alpha(v_1+v_2))$ and each further row costs at most
$C_K k^{-1}(e^{-v_1}+e^{-v_2})$ even if both entries are pinned,
using the bounded conditional density for the second entry. With
(C4), the normalized integrand is therefore bounded by
\[
 C_K e^{-\alpha(v_1+v_2)}
 (1+e^{-v_1}+e^{-v_2})^4 e^{-c_K\max(0,-v_1,-v_2)^2}.
\]
This is integrable. These estimates also justify the pin differentiations
under the integral, using the same bounds with enlarged constants for
bounded shifts of the specified entries.

### Summing the terms

For $p\notin D$, multiplying by $k^q$ and summing over $p$ averages
the preceding expectation over $p$ with weight $1/k$. The first sum
in (C6) may be omitted at cost $O_B(\eta)$ by row Cauchy–Schwarz.
For $p\in D$ multiplying by $k^q$ gives the contribution as written.
In particular when $q=2$,
\[
 \begin{split}
 k^2 D_{ij}^2 F_t(0)
 &= 2\alpha(1+\alpha)e^{t z_{ij}}
       +2r^2\alpha^2e^{rt z_{ij}}-4\alpha e^{t z_{ij}}+o(1)\\
 &=-2r\alpha^2(e^{t z_{ij}}-r e^{rt z_{ij}})+o(1).              \tag{C7}
 \end{split}
\]
Indeed, for a winner outside the edge the two nonwinning pins are in
the same column or in different columns, giving the first two terms.
For $p=i$ the two derivatives in row $j$ must use the same column
$b$, so the contribution is
$-\alpha^3\sum_b(\sum_a\Sigma_{ab})^2 e^{t z_{ij}}=-2\alpha e^{t z_{ij}}$.
The case $p=j$ gives the same amount.

For $q=3,4$, $k^qD_{ij}D_{ln}F_t(0)$ is a constant depending only on
$q,r$ plus $o(1)+O_{B,r}(\sum_{a<b\in D}|z_{ab}|)$, by (C6) with all
internal entries set to zero. The signed sum of the weights $z_{ij}z_{ln}$
over ordered pairs of edges meeting in one vertex is
$-\sum_{i,j}z_{ij}^2$, by the zero row sums. Over disjoint edges it
is $\tfrac12\sum_{i,j}z_{ij}^2$ by squaring the total edge sum.
Thus both constant contributions are $o(\eta^2)$ in (C5).
The absolute sum with factor $k^{-q}$ is $O(\eta^2)$ by Cauchy–Schwarz,
and with one extra $|z_{ab}|$ it is $O(\eta^3)$. For the latter bound
extend the nonnegative sums to all indices. Average out vertices of
degree one successively at cost at most $\eta$ each by the row square
bound. A remaining double edge costs $\eta^2$ and a triangle costs
at most $\eta^3$ by the Frobenius norm bound on the trace of the cube
of $(|z_{ij}|/k)$. These exhaust the possibilities because the two
original edges are distinct.

Only (C7) remains. Integrating (C5) against $1-t$ gives (C1), since
\[
 z^2\int_0^1(1-t)(e^{tz}-r e^{rtz})\,dt
                 =e^z-1-(e^{rz}-1)/r .
\]
All errors are uniform in $t<1$ and $L(t)\to S(R)/s$ as $t\uparrow1$
by Gaussian convergence and null ties, also when $R$ is singular.

## Locating the fit

Suppose $k\to\infty$ and $\liminf S(f)/s\ge1$. Use the reduction
through [(7) of the two-block proof](TWO_BLOCK_SIMPLEX.md), before any
block structure is used. It imports Lu v1 (5.2), (5.4), Theorems 9.1
and 10.3, (9.5) and Lemmas 16.1–16.2. It gives $S(f)/s\to1$ and
equivariant unit directions $b_i$ such that, writing
$P_i=(k\bar\Phi(\langle b_i,W\rangle))^{-\beta}$, we have
$\mathbb E\max P_i\to G_0$ and $\mathbb E P_L\to G_0$ for a draw
$L$ from $f$. Indeed (7) permits the same layer integration for the
chosen index as for the maximum, summing errors at fixed levels and
using the two upper-tail bounds there.

For arbitrary standard Gaussian scores $X_i$, Lu's Lemma 10.1 gives
the independent limiting upper bound $1-\exp(-v^{-1/\beta})$ on the
tail of their maximum power score at level $v>0$. Its integral is
$G_0$. Attainment of this limiting integral forces tail convergence
at each level, by compactness of monotone tails, continuity of the
bound and domination by $\min(1,v^{-1/\beta})$. In particular
$d(\max X_i-d)$ then has the standard Gumbel limit.

The common projection on $\bar b=k^{-1}\sum b_i$ is independent of
the centered projections by transitivity. Necessarily $d|\bar b|\to0$.
In fact the scaled maximum of the standardized centered projections
is bounded above in probability and any subsequential limit on the
extended line is stochastically bounded above by a standard Gumbel.
If $d|\bar b|\to\infty$ the scaled uncentered maximum goes to
$-\infty$ in probability by the scale factor $\sqrt{1-|\bar b|^2}$,
including the constant family separately. If $d|\bar b|\to a<\infty$
the limiting scaled maximum is bounded in law by a standard Gumbel
plus an independent $aN-a^2/2$ for a standard normal $N$. Its limiting
power expectation is thus at most $G_0 e^{-\beta(1-\beta)a^2/2}$ by
Mills' ratio and the union bound. This proves the claim.

Centering the $b_i$, scaling to the lengths in (F) and adding the dummy
there now changes all scaled heights by $o_P(1)$ simultaneously, since
$\max|\langle b_i,W\rangle|=O_P(d)$. Also
\[
 \frac{w(d+u/d)}s\longrightarrow \frac{e^{\beta u}}{\alpha G_0^2},
 \qquad
 \frac{w(d+u/d)}s+\frac{w'(d+u/d)}{ds}\le C e^{\beta u}.           \tag{C8}
\]
Use $s\sim e^{\beta d^2}G_0^2/(k\sigma)$, the scalar density formula
and integration. The union bound $k\Pr(d(X_i-d)>u)\le C e^{-u}$
gives uniform integrability. Thus the objective in (F) divided by
$s$ tends for this candidate to $1/(\alpha G_0)$, the limiting upper
bound for every family. The same holds for any maximizer and for
its largest $w$ score. In particular its scaled maximum has the Gumbel
limit. By [(1) of the maximum comparison](TRANSITIVE_MAXIMUM.md)
this forces $\eta\to0$, without (W).

Assume henceforth (W). Put $I=\arg\max T_i$, $C_i=1_{\{i=I\}}$,
$D_i=f_i-C_i$. The expected difference of the largest and selected
$w$ scores is $o(s)$. On any compact scaled height interval the
expected number of ordered pairs in the interval within scaled
separation $\varepsilon$ is $O(\varepsilon)$ by (C2). By tightness
of the maximum and strict increase in (C8) this proves
$e:=\mathbb E(1-f_I)\to0$.

## Conditional comparison

Write $h_i^\theta$ for the conditional winning probability of label $i$
in $rT+\sigma N$ with independent noise vector $N$ of covariance
$I_k+\theta E$, $0\le\theta\le1$. Use
\[
 h_i=h_i^0,\quad \widehat h_i=h_i^1=T_r C_i,\quad
 g_{Ij}=G_0(h_I-h_j)/s,\quad J=G_0^{-1}\mathbb E\sum_{j\ne I}f_j g_{Ij},
 \quad Q=\|T_{\sqrt r}D\|_2^2.
\]
Use $u_i=d(T_i-d)$, $u=u_I$, $v=d(T_I-T_j)$ and $u_-=\max(0,-u)$.
We need the following two bounds
\[
 |\mathbb E\langle D,\widehat h-h\rangle|=o(s\eta\sqrt J),\qquad
             Q\le (2r+o(1))sJ+o(s\eta^2).                        \tag{C9}
\]
Terms with zero factors in the mixed bound vanish identically.

### Price of a changed label

The argument of (10)–(11) of the two-block proof gives
$g_{Ij}\ge H_*\min(1,v)$ with $H_*^{-1}$ having bounded moments of every
fixed order. We detail the adjustment, including conditioning on
$T_i=d+u/d,T_j=d+(u-v)/d$ for $0<v\le1$ and $I=i$. In such integrals
we use the conditional Gaussian law given the two heights **before**
imposing $\mathcal B=\{\max_{l\ne i,j} T_l\le T_i\}$.

For $0<\zeta<1-r$, let $b$ be the first integer $b\ge0$ at which
the sum of conditional noisy marginal exceedance probabilities at
$y=\max(d+b/d,rT_I+\zeta d)$ is at most $1/2$. For every fixed positive
integer $q$, $\Pr(b>L)\le C_{q,K}e^{-qL/2}$ at integers $L\ge0$, also
under the two pins with $|T_i|,|T_j|\le Kd$ (take the actual maximum
for this definition). Indeed each summand is $o(1)$ uniformly, so
after deleting the pinned indices the sum over ordered distinct
$q$-tuples of products is bounded below by $3^{-q}$ on failure at $L$,
by successive deletion. Bound the expectation by using height $d+L/d$
instead. For each such tuple the Gaussian means are $O_K(1/d)$,
covariance $I_q+O_q(d^{-2})$. The density is bounded by a constant
times independent centered densities of variance $1+C_{q,K}/d^2$
(absorb the linear terms by completing the square). Mills' bounds
give $C_{q,K}k^{-q}e^{-qL/2}$ after integration.

Require the noisy leader to exceed $y$, label $j$ to be below its
mean, and all others below $y$. In the exchange identity (11) there,
the margin is then at least $\zeta d$. For $u_-\le d^2/2$ and $b\le d^2$
this gives slope $H_*=c\exp[-C(u_-+b)]$ by the scalar tail estimate.
Everywhere one can take $c/(ks)$ instead, by requiring noise for $I$
above $d$, for $j$ below zero and all others below $d$. Use the better
applicable bound. By (C4) without pins and the bounds for $b$ this gives
the stated moments. In particular $J=0$ forces $D=0$. Also $J=o(1)$ by Hölder since $e\to0$
and $h_I/s$ has bounded moments of some order greater than one by the
one-pin estimate below. For transfers with $v>1$ let $e_F$ be their mass
and $D_F$ their signed difference. Hölder gives
$e_F=O_\xi(J^{1-\xi})$ for each fixed $0<\xi<1$. The transitive
small-set bound from the two-block proof gives, taking $\xi$ small,
\[
              \|T_{\sqrt r}D_F\|_2^2\le Cs e_F^{2-2\beta}=o(sJ).
                                                                    \tag{C10}
\]
At fixed $u$ and $v\to0$, uniformly in both pins,
\[
                 g_{ij}/v\ge \beta e^{\beta u}-o_P(1)
                          \quad\text{on }\mathcal B.              \tag{C11}
\]
Indeed the product of conditional noisy cdfs on the other labels at
$d+t/d$ tends in probability to $\exp(-e^{-t})$ by (C3) for one and
two independent noise draws given $T$, locally uniformly by monotonicity.
The exchange identity with the noisy winning height in a compact scaled
interval and the noisy $j$ within $\sqrt d$ of its mean gives (C11)
exactly as in (17) of the two-block proof.

### A conditional moment estimate

For $\eta>0$ put $A_{lm}=z_{lm}/\eta$ and
$R_i^*=(\widehat h_i-h_i)/(s\eta)$. Take these quantities zero when
$\eta=0$. Write $\|\cdot\|_{p\mid P}$ for a conditional norm given
$T_i$ alone or the pair $T_i,T_j$ with values in $[-Kd,Kd]$.
For any
\[
                       1+1/r<p<1+1/r^2
\]
we claim
\[
 \|h_i/s\|_{p\mid P}+\|R_i^*\|_{p\mid P}
        \le C_{p,K}e^{\beta u_i}(1+1_{\{j\text{ pinned}\}}|A_{ij}|).
                                                                    \tag{C12}
\]
On compact scaled heights with both pins,
$\|R_i^*\|_{2\mid P}=o(1)(1+|A_{ij}|)$ uniformly.
The interval for $p$ matters when taking a maximum over labels.

Here are details. Differentiate $h_i^\theta$ in $\theta<1$. By
Gaussian differentiation the derivative divided by $s\eta$ is
$\sigma^2/s$ times a sum of second shift derivatives (shifts in
units $1/d$) over edges $lm$ with weights $A_{lm}$. As in (C5),
pin winner $i$ at $y=d+t/d$. For an edge avoiding $i$ both other
endpoints are pinned at $y$, with positive sign. For an edge $il$,
pin $l$ with negative sign, then differentiate in $i$. This gives
a density multiplier bounded by $C(1+(|y|+|T_i|+|T_l|)/d)$ or
pins one more scalar with regression coefficient $O(d^{-2})$.
These rules hold for the noise law with the means $rT$ fixed.
Integrated absolute bounds before division by $s$ are polynomial
in $k$ uniformly for arbitrary drifts. To see this, integrate the winning density
with polynomial factors in its centered noise, and bound the other
conditional densities times their noise polynomials by constants
after regression on the winning noise. Here $|A_{lm}|\le\sqrt k$.
Thus differentiation and passage to the endpoint by continuity
are valid, even if $R$ is singular.

It suffices in (C12) to keep $|T_l|\le K'd$ for all $l$ and
$|t|\le K''d^2$, choosing successively large constants depending on
$K,p$. The discarded $L^p$ cost can be made $O(k^{-M})$ for any
prescribed $M$ by the conditional marginal tails, the preceding
polynomial bounds and finally the winning density tail. Inside this
box the scaled joint noise pin density divided by $s$ is at most
\[
 C e^{-\alpha t+\beta u_i}\prod_{l\text{ additionally pinned}} P_l,
 \qquad P_l=\phi_\sigma(y-rT_l)/d,
\]
by the fixed-size inverse comparison and the scalar winning density.
Here $\phi_\sigma$ has deviation $\sigma$. Each term also contains a
conditional survival probability for the other noisy labels.

We give the needed bounds for the sums of these products. In the
following moment estimates constants may depend on the fixed boxes.
For the free labels, any bounded number of distinct $T_l$ have joint
density on the box at most a constant times independent standard
densities, also after further fixing boundedly many entries in the box.
For $a\ge1$ a fixed power,
\[
 \mathbb E P_l^a\le C_a e^{C_a t_-} k^{-a/(1+(a-1)r^2)}
\]
for a single independent standard input, by completing the square
and using $e^{-d^2/2}\asymp d/k$. For weights $b_l\ge0$ with
$\sum b_l^2\le k$ this gives
\[
 \left\|\sum_{\rm free} b_l P_l\right\|_{q\mid P}
                 \le C_q e^{C_q t_-},\qquad 1\le q<1+1/r^2,       \tag{C13}
\]
with the box restriction understood. Indeed $\sum b_l^a\le k$ for
$1\le a\le2$, and at most $k^{a/2}$ for $a>2$, so every multiplicity
$a\in[1,q]$ gives a bounded summed factor apart from $e^{C_qt_-}$.
For nonintegral $q$ expand the integer part of the power. The remaining
fractional power is at most the sum of those powers for the already
used indices plus the fractional power of the unused sum. Condition
on the used entries and apply Jensen to the last term using its
bounded first moment. This proves (C13). For $b_l=1$ the same proof
works at every finite $q$.

The two-free-label sum $\sum_{l\ne m}|A_{lm}|P_lP_m$ has the same
bound. For $q<q'<1+1/r^2$ use
\[
 \sum_m P_m B_m\le (\sum_m P_m)^{1-1/q'}
                      (\sum_m P_m B_m^{q'})^{1/q'},\qquad
 B_m=\sum_{l\ne m}|A_{lm}|P_l.
\]
Use Hölder and condition on $T_m$ for the last sum by (C13).
Products with additional unweighted sums are allowed by the same
slack in the exponent. The fixed input $j$ costs at most a bounded
$P_j$ and possibly the extra factor $|A_{ij}|$ on edge $ij$.
To retain decay for $t<0$, apply weighted Hölder to the sum of
nonnegative density bounds times survival probabilities. The sum
without survival has the stated $q$ moments. The sum **with**
survival has first moment at most
$C(1+|A_{ij}|)e^{Ct_- - c t_-^2}$ after removing the common
$e^{-\alpha t+\beta u_i}$ bound. Indeed integrate the free $T$
first, using the actual joint noise pin densities (comparable to
the product on the box), and apply (C4) to the noisy column given
the input and noise pins. More explicitly the winner density
$P_i$ is deterministic given $T_i$ and factors out by conditioning
on that noise. Each free additional noisy pin then has density
at most $C e^{t_-}/k$ in scaled units, and a pin over $j$ costs
at most $C$. The absolute row sums of $A$ are at most $k$.
Interpolating between this first moment and the bound without
survival at $q>p$ gives integrable decay. This also applies with
no extra pins to $h_i$. Integration proves (C12).

For the compact improvement, truncate $t$ to a compact interval
by the preceding estimates. Terms with an extra regression coefficient
are negligible by (C13). Terms pinning the noisy $j$ are negligible
after division by $1+|A_{ij}|$ since $P_j=o(1)$ there. On the box
the winning density derivative multiplier tends uniformly to
$(1-r)/\sigma^2=\alpha$ by the noise inverse formula. It remains to
check cancellation of the signed sums for one or two free pins.

Square such a sum at fixed $t,\theta$ using two independent noise
replicas given $T$. Terms sharing a free label between replicas are
$o(1)$ in total absolute value. For each distinct free label the
summed weight count can be bounded using the root mean square one
of each row of $A$ and Cauchy–Schwarz. In detail the average of
$|A_{il} A_{il'}|$ or $|A_{lm}A_{l'm'}|$ over all assignments of
the distinct free indices, allowing the prescribed coincidences
between replicas, is at most one if extra coincidences are allowed
and zero diagonals used. Each label pinned once costs $O(1/k)$,
whereas a shared one costs $O(k^{-2/(1+r^2)+o(1)})$ by (C2).
The two winner pins over $i$ cost $O(s^2)$ given $T_i,T_j$.
For disjoint free indices the product of pin densities divided
by $s^2$ times the conditional survival is, with $a$ free indices,
\[
 k^{-a}\left(c(t,u_i)+o(1)+
      O\left(\sum_{\ell\ \mathrm{free\ pin},\,m\ \mathrm{pinned},\,m\ne\ell}
                           |z_{\ell m}|\right)\right).
\]
Here the sum includes the original two input indices as possible
$m$. This follows from (C2)–(C3) by division by the input density.
The $ij$ exponential cancels because the winning noises are independent
of both inputs and are pinned over $i$. Unpinned noisy partners in a
row with a single noise pin have regression coefficient $r^2$, and
over the input $j$ the coefficient is $r$. The box truncation can
be dropped here by the polynomial tail bounds. The displayed error
averages to $o(1)$ even with the two weights. For example truncate
each absolute weight at $M$. The cost of the omitted products in
this disjoint sum is $O(1/M)$ by row second moments and independence
of the free indices under uniform sampling with replacement. For
bounded weights use the row first absolute moment of $z$, at most
$\eta$. Finally the signed sum of the constant term vanishes up to
$o(1)$ by the row sums of $A$. Excluding the two fixed labels costs
$O(1/\sqrt k)$ by Cauchy–Schwarz, and coincidences between the
free sets cost $O(1/k)$ by the preceding count. This proves the
compact assertion by integration.

### Averaging a smoothed test over competitors

Write $U=(W,N_0)$ and $t_i=(a_i,1/\sqrt k)$ so $T_i=t_i\cdot U$.
For unit vectors $v_j$ in a Gaussian space, $k-O(1)$ in number,
suppose their off-diagonal inner products are at most $C/d^2$
in absolute value and their off-diagonal root mean square is
$o(d^{-2})$. For $V=T_c F$, $0<c<1$, $\|F\|_2\le1$, let
$E_j$ integrate the $v_j$ coordinate. For some $p>2$ and $\gamma<1/2$
we have
\[
 \operatorname{avg}_j
 \|V|_{v_j\cdot U=y_j}-E_j V\|_p^2
       \le o_K(1)+ k^{-1}\exp(\gamma Y^2),\quad
                 |y_j|\le Y\le Kd.                               \tag{C14}
\]
The norm uses the remaining coordinates. Here $U$ denotes a standard
Gaussian in the space in question. This estimate uses no stabilizer.

Indeed choose $c<b<a<a'<1$, $p=1+(b/c)^2$. Decompose $F_n$,
the degree-$n$ Hermite part, according to degree $m$ in $v_j$,
with transverse coefficients $F_{n,m,j}$ in the orthonormal Hermites
$h_m=\mathrm{He}_m/\sqrt{m!}$. Gaussian hypercontractivity on the
transverse space bounds the norm for the sum at each $m$ by
\[
 |h_m(y_j)|\left(\sum_{n\ge m} b^{2(n-m)} c^{2m}
                  \|F_{n,m,j}\|_2^2\right)^{1/2}.
\]
For $l\ge1$ we have
\[
 \operatorname{avg}_j\sum_{m\ge l}\|F_{n,m,j}\|_2^2
 \le {n\choose l}\big(O(1/k)+o(1)(C/d^2)^l\big)\|F_n\|_2^2.       \tag{C15}
\]
In the symmetric tensor model of normalized Hermite chaos, projecting
$l$ specified slots on $v_j$ has squared norm
$\sum_{m\ge l}\binom ml\|F_{n,m,j}\|_2^2/\binom nl$ by counting
positions. The frame operator on those slots has norm equal to the
Gram norm of the $v_j^{\otimes l}$ divided by their count. Bound its
off-diagonal part by Frobenius norm using the hypotheses, uniformly
in $l$. This proves (C15).

For $1\le m<L=\lceil d^2/\log d\rceil$ sum the displayed norm
bounds in root mean square over $j$, using (C15) with $l=m$,
$\sup_n b^{2n}\binom nm\le(1-b^2)^{-m-1}$, and
$|h_m(y)|\le(|y|+\sqrt{m+1})^m/\sqrt{m!}$ from the normal moment
formula $\mathrm{He}_m(y)=\mathbb E(y+iZ)^m$. The off-diagonal
part costs $o(1)\sum_m C_K^m/\sqrt{m!}$ and the diagonal part
$k^{-1/2}\exp(o(d^2))$ by the factorial bound. For $m\ge L$,
Cauchy–Schwarz with weights $a^m h_m(y_j)$ and (C15) at $l=L$
bound the squared average norm (mean of squared norms) by
\[
 C e^{a^2Y^2/(1+a^2)}
 (O(1/k)+(C/d^2)^L)(1-(b/a)^2)^{-L-1}.
\]
Here we used Mehler's formula for the sum of squared weights.
The last factors cost $k^{-1+o(1)}$. Split at $Y=d$ and enlarge
the exponent to $\gamma=(a')^2/(1+(a')^2)$ to obtain (C14).
For arbitrary $Y$ the individual squared norm is at most
$C\exp(\gamma Y^2)$ by the same Cauchy bound without (C15).
The arguments apply first to polynomials and then by these norm
bounds to $L^2$ functions.

### Transfer estimates

We spell out the limiting argument since a disagreement can be
smaller than any fixed power of $k$. For tests $B_{ij}$ on $0<v\le1$
put
\[
 \mathcal R_\Lambda(B)=\mathbb E\sum_{j:0<v\le1}
                         (B_{Ij}-\Lambda g_{Ij})_+ .
\]
Use either $B_{ij}=|R_i^*|+|R_j^*|$, the constant one, or
\[
 B_{ij}=G_0(H_j-H_i)/\sqrt s,\qquad
 H_i=T_c\psi_i,\quad c=\sqrt r,\quad \|\psi_i\|_2^2=1/k,           \tag{C16}
\]
for equivariant tests. For the last test factor out the coordinate
$T_i$ as in (20)–(21) of the two-block proof,
\[
 H_i|_{T_i=x}=N(x)V_i(x)/\sqrt k,\quad
 N(x)=\sigma^{-1/2} e^{\beta x^2/2},\quad
 V_i(x)=T_c^{(t_i^\perp)}F_i(x),\quad \|F_i(x)\|_2\le1.
\]
The normalized one-dimensional kernel inner product gives
$\|F_i(x)-F_i(y)\|_2\le C|x-y|$. View all transverse functions
as functions on the full Gaussian space by ignoring $T_i$.

On pinning $T_i=x=d+u/d$, $T_j=y=x-v/d$, use (C14) on $t_i^\perp$
with
\[
 v_j=(t_j-R_{ij}t_i)/\sqrt{1-R_{ij}^2},\qquad
 y_j=(y-R_{ij}x)/\sqrt{1-R_{ij}^2}.
\]
The hypotheses hold uniformly in $i$ by (W) and $\eta\to0$. On compact
$u$ intervals as $v\to0$, (C16) under the pins equals
\[
 e^{\beta u} B_{ij}^0+o_{L^2}(1),\qquad
 B_{ij}^0=E_{ij}(V_j(d)-V_i(d)),                                  \tag{C17}
\]
in mean square averaged over ordered distinct pairs. Here $E_{ij}$
integrates the span of $t_i,t_j$. Indeed $N(x)/\sqrt{ks}\sim
e^{\beta u}/G_0$ and $E_{ij}$ is contractive. For the reversed term
the first pinned coordinate is $y$, also common to all pairs.
The **errors** from (C14) even have vanishing average of squared
conditional $L^p$ norms. The $B_{ij}^0$ themselves have uniformly
bounded $L^p$ norm and gradient $L^2$ norm by smoothing.

For clarity we give details of the uniform integrals behind (C17).
Change variables to $u,v$ and average over ordered distinct pairs.
The density before $\mathcal B$ is $k(k-1)$ times the two-coordinate
density divided by $d^2$. If this is at most $D_0$, the restricted
test has norm at most $M$ in $L^p$ for some $p>2$, the event has
probability at most $P$ and $g_{ij}\ge h v$, all uniformly over
$0<v\le1$, the integral per $du$ in $\Lambda\mathcal R_\Lambda$
is bounded by
\[
                        C_p D_0 M^2 P^{1-2/p}/h.                   \tag{C18}
\]
This is (18) of the two-block proof, integrating the minimum of
$MP^{1-1/p}$ and $M^p/(h\Lambda v)^{p-1}$ in $\Lambda v$.
The bound may be applied separately for each pair.

Outside $|x|\le Kd$ the density is bounded by
$k^C e^{-(1-O(d^{-2}))x^2+C|x|/d}$. Use the individual version of
(C14) and the polynomial derivative bound for $R_i^*$ with the
universal slope. As $\beta+\gamma<1$, the resulting integral is
$o(1)$ for $K$ large. Inside the box use
$D_0=C_K e^{-2u-u^2/d^2}$ and $P\le C_K e^{-c_K u_-^2}$ by (C4).
For $|R_i^*|+|R_j^*|$ take $M=C_K e^{\beta u}(1+|A_{ij}|)$, whose
square has average $O_K(e^{2\beta u})$. For (C16) the mean square
of the bounds $M$ can be taken to be at most
\[
 C_K e^{\beta(x^2-d^2)}(1+k^{-1}e^{\gamma x^2}).
\]
Indeed $y_j^2=x^2+O_K(1)$ and the proof of (C14) bounds the
norms uniformly over those pin values, by taking the supremum of
the scalar Hermite bounds (for high degrees use the supremum of the
**sum** of squared weights). For the changing first argument $y$
of $F_j$ in the reversed term, write $F_j(y)=F_j(x)-\int_y^x
F_j'(t)\,dt$ and use the same bounds on the derivative integrated
over $[x-1/d,x]$. Thus these are bounds on the supremum of the
conditional norms as required by (C18).

Use the universal slope on $u_->d^2/2$ or $b>d^2$. Their probability
factors absorb any polynomial cost by (C4) and the arbitrary tail
exponent for $b$. Else sum over $b$ using the improved slope, taking
the geometric mean of the probability bounds for $b$ and for
$\mathcal B$. The resulting bound has uniform integrable tails since
on the negative side it costs at most $C_K\exp(C_K u_- -c_K u_-^2)$
and on the positive side it decays exponentially since
$\beta+\gamma<1$. This proves $\Lambda\mathcal R_\Lambda=O(1)$.
For the residual test it is $o(1)$ by its compact improvement in
(C12), using an intermediate exponent between two and $p$ and
$\operatorname{avg}(1+|A_{ij}|)^2=O(1)$. For (C16) the error in
(C17) on compact $u$ intervals has $o(1)$ contribution on integration
by (C18) with the small averaged squared norm from (C14), including
the derivative argument above, and the $O(1/d)$ variation in $F_i$
after projection. For $v$ away from zero the scalar factors
$N(y)/\sqrt{ks}$ remain bounded on these compact intervals. Keep
the corresponding projected terms with their actual scalar factors
until taking $v\to0$. They have uniform $L^p$ norms, so the two
bounds giving (C18) allow removal of large $\Lambda v$ tails there,
first for bounded $b$, then using the summable bound in $b$.
For this tail estimate only, split a projected term $A$ and error
$E'$ by $(A+E'-\Lambda g)_+\le(A-\Lambda g/2)_+
+(|E'|-\Lambda g/2)_+$. Use the full slope on compact intervals to
retain the constant.

The transfer cost for a test on the near pairs is bounded above by
$\Lambda G_0J+\mathcal R_\Lambda(B)$. Optimizing gives $O(\sqrt J)$
for one and $o(\sqrt J)$ for the residual test. For far transfers,
$\max_i |R_i^*|$ and $\max_i h_i/s$ have bounded moments of some
order greater than two. To see this, integrate the one-pin bound
(C12) against $k\phi(d+t/d)/d\le Ce^{-t}$. For $t\ge0$ use exponent
$2<q<1/\beta$, and for $t<0$ use exponent $p>1/\beta$ and bound
the smaller power of the maximum by one plus its $p$-th power.
Outside the box use the polynomial bound and Gaussian tail, choosing
$K$ large at the start. Therefore the far part for the residual
is $o(\sqrt J)$ by Cauchy–Schwarz against $H_*$, its inverse moment
bounds and $e_F\to0$. This proves the first part of (C9).

## Why the first Hermite degree cancels

We need the size of the transverse component of the fitted **winner's**
moment. Put $\Pi_i=I-t_it_i^\top$. With $\varphi_\rho$ the standard
bivariate density of correlation $\rho$, define
\[
 L_{ij}=\frac{k^2}{d^2 s}\int w'(x)\varphi_{R_{ij}}(x,x)
             \Pr(\max_{l\ne i,j} T_l\le x\mid T_i=T_j=x)\,dx .
\]
Then $L_{ij}=L^0+O(|z_{ij}|+\eta)$ where $L^0$ is its common value
at identity covariance. We need the relative estimate even if
$\eta$ is arbitrarily small. Along $I_k+tE$, differentiate this
integral by the density identity in (C5), once. Equivalently apply
$\sum_{l<m}z_{lm}\partial_l\partial_m$ for shifts by $1/d$, treating
$i,j$ as density pins and holding $x$ fixed. The terms before their
weights are bounded by $C k^{-a}$ where $a$ counts distinct endpoints
outside $\{i,j\}$. Indeed first pin those $a$ coordinates, then
differentiate the pinned density or the remaining rectangle, exactly
as after (C6). Every extra unspecified pin costs a bounded summed
factor. In units $x=d+u/d$, the scaled pair density times $k^2$ is
bounded by $C_K e^{-2u}$ in the box, $w'(x)/(ds)\le Ce^{\beta u}$,
each extra distinct row costs $C_K e^{-u}/k$, and (C4) handles
negative $u$. Outside the box the finite densities absorb polynomial
costs. This proves the asserted derivative bounds uniformly up to the
endpoint by integration, and the absolute row sums of $z$ are at most
$k\eta$. The endpoint integral is continuous since remaining coordinates
have positive conditional variances by the three-coordinate bound.

Gaussian integration by parts in $t_i^\perp$ gives
\[
 \Pi_i\mathbb E[C_i w'(T_i)U]
             =-\frac{d^2s}{k^2}\sum_{j\ne i} L_{ij}\Pi_i t_j.    \tag{C19}
\]
One can condition on $T_i=x$ and differentiate the other upper
bounds under translation in the transverse space. Two simultaneous
facets have zero boundary mass by the same three-coordinate bound.
The common term is proportional to $\Pi_i\sum_j t_j$. The rest
has norm at most
\[
 \frac{C d^2s}{k^2}\sqrt{k}\eta\,\sqrt{1+k\eta/d^2}
                   =o(ds\eta/k),
\]
since $\|R\|_{\rm op}\le1+\|E\|_{\rm F}$. Meanwhile differentiating
(F) on its sphere gives
$\mathbb E[f_i w'(T_i)U]=a_*+\lambda t_i$ for a common vector $a_*$
and scalar $\lambda$. Indeed the first components form an intertwiner,
so centering them gives the gradient on the full linear parameter
space. The dummy component is common by transitivity. Thus the
transverse moments of $D_i$ are, up to $o(ds\eta/k)$, projections
by $\Pi_i$ of a **single** vector.

## Conclusion

It suffices to prove the second bound of (C9) on subsequences with
$Q/s$ bounded below by a positive multiple of $J+\eta^2$, since
subsequences with ratio tending to zero already satisfy the bound
(with an $o(J+\eta^2)$ remainder). We may take $J>0$.
In (C16) set $\psi_i=T_{\sqrt r}D_i/\sqrt Q$, of squared norm $1/k$
by transitivity. The constant parts of $V_i(d)$ coincide. For any
linear coordinate $Y$ perpendicular to $t_i$, regression gives
\[
 \mathbb E[Y V_i(d)]=
 \frac{\sqrt k}{N(d)\sqrt Q\,\phi(d)}
                       \mathbb E[D_i w'(T_i)Y].
\]
This is the regression calculation after (25) of the two-block proof.
The multiplier is $O(k/(ds\sqrt{J+\eta^2}))$. By (C19) and the fit,
the linear parts therefore agree to $o(1)$ **after** applying $E_{ij}$
to the two terms in (C17). The remaining degrees have norm at most
$c^2=r$ by transverse smoothing. Their mean squared difference before
projection is at most $2kr^2/(k-1)$ by expanding the sum. Contractivity
and reversal of the ordered pair now give
$\operatorname{avg}_{ij}\mathbb E[(B_{ij}^0)_+^2]\le r^2+o(1)$.

As $k,\Lambda\to\infty$ put $v=l/\Lambda$. At fixed $u\in\mathbb R$, $l>0$, the summed density before $\mathcal B$ equals
$e^{-2u}+o(1)$ in pair average absolute error by (C2) and $\eta\to0$.
By (C11) and (C17) the integrand in $\Lambda\mathcal R_\Lambda$
is bounded above to $o(1)$ by
\[
 e^{-(2-\beta)u}\operatorname{avg}_{ij}
             \mathbb E[1_{\mathcal B}(B_{ij}^0-\beta l)_+].
\]
Here the expectation uses the Gaussian transverse to both pins.
The indicator may be replaced by $\exp(-e^{-u})$ up to $o(1)$.
Indeed its expectation and its joint expectation at fixed positive
noise correlation less than one tend to this number and its square.
For two transverse copies, the residual covariance is the Schur
complement after the two pins, with cross-covariance a fixed multiple
of it. The threshold shifts and standardization are the same as
in (C3), so that proof applies to both copies together. Thus each
fixed positive Hermite degree of the indicator has vanishing norm.
The other factor has bounded gradient energy and $L^2$ norm by (C17)
and Lipschitz truncation, so its squared tail above degree $m$ is
$O(1/m)$. This proves the replacement uniformly. The compact bounds
above justify integration of the positive excess by dominated
convergence. Remove the tails by (C18), then integrate the nonnegative
major term first in $l$ and then in $u$ to obtain
\[
 \limsup \Lambda\mathcal R_\Lambda\le
        \Gamma(2-\beta)r^2/(2\beta)=G_0 r/2 .
\]
Since $\sqrt Q=\mathbb E\langle D,H\rangle$, (C10) by self-adjointness
and the near-pair bound give
\[
 G_0\sqrt{Q/s}\le o(\sqrt J)+\Lambda G_0J+\mathcal R_\Lambda .
\]
Take $\Lambda=\sqrt{r/(2J)}$ to get (C9). Finally
\[
 1-S(f)/s=1-S(R)/s+2J-2\mathbb E\langle D,\widehat h-h\rangle/s-Q/s
           \ge (c_{r,B}-o(1))\eta^2+(2-2r-o(1))J .
\]
This forces $R=I_k$ and $f=C$ almost surely on any sequence of
ties or violations under (W), eventually. Removing the dummy leaves
the intertwining simplex, proving TC.

## Applications and the remaining case

**Large stabilizer orbits.** Fix $\varepsilon>0$. If every orbit of
the stabilizer of $i$ on the other labels has size at least
$\varepsilon k$, then the comparison and rigidity hold without
any fit hypothesis for all sufficiently large $k$ depending only
on $r,\varepsilon$. Indeed a sequence of counterexamples or
nonsimplex ties would have $\eta\to0$ for every fit. Invariance makes
the largest scaled off-diagonal entry in absolute value at most
$\eta/\sqrt\varepsilon$, contradicting TC. This also works for
orbits of **unordered** pairs with at least $\varepsilon k^2/2$
elements, by the same average. In particular it applies to any fixed
number $m\ge2$ of equal blocks of size $n\to\infty$ with independent
within-block permutations and any transitive action on the blocks.
The stabilizer orbits have sizes at least $n-1$. This gives the
limiting plurality inequality for these groups on uniform ballots
under (35.1) by Lu's Lemma 35.3, as in [TB3](TWO_BLOCK_SIMPLEX.md).
Here one fixes a sufficiently large label count first, then lets the
number of ballots tend to infinity.

**Linear scores.** The Gaussian inequality and rigidity hold under (W) on the
given centered and normalized scores of a transitive linear winner,
without computing (F). In fact the following rigidity observation
applies even outside (W).

Suppose $S(f)/s\to1$ and let $U_i=\langle b'_i,U\rangle$ be
any fit in (F). By the maximum limit proved above, Lu v1 Theorem 17.1
applies under its hypothesis (17.1) to these unit vectors. In
particular the heights $l_i=d(U_i-d)$ on each fixed window bounded
below tend to a Poisson process of intensity $e^{-l}dl$, and
$d^2|\langle b'_i,b'_j\rangle|\to0$ in probability uniformly over
distinct labels seen there, by (17.4). The limiting gap and (C8)
imply that a draw from $f$ chooses the largest $U_i$ with probability
tending to one. This includes the possibility of ties, resolved
arbitrarily. Now suppose that such a draw also maximizes
$T_i=\langle t_i,U\rangle$ with probability tending to one, with
equivariant unit vectors centered and normalized as in (F) using
the same dummy. Then
\[
                        d\|t_i-b'_i\|\to0 .                       \tag{C20}
\]

Here is a proof to handle possible exceptional pairs. Set
$c=\langle t_i,b'_i\rangle$ (independent of $i$) and
$w_i=(t_i-c b'_i)/\sqrt{1-c^2}$ when $|c|<1$. If
$d\sqrt{1-c^2}\ge\epsilon>0$ along a subsequence, these unit vectors
have mean of norm $(1-c)/\sqrt{k(1-c^2)}=o(1)$. Write
$Z_i=\langle w_i,U\rangle$. With probability bounded below we see
two labels $i,j$ with $0\le l_i,l_j\le1$ and
$|Z_i-Z_j|>\xi$ for some fixed $\xi>0$. To verify this, a fixed
positive fraction of ordered pairs have $\|w_i-w_j\|\ge1$ by the
mean bound. For all but $o(k^2)$ pairs the cross inner products
$\langle w_i,b'_j\rangle,\langle w_j,b'_i\rangle$ tend uniformly
to zero after discarding a suitable exceptional set. Indeed
$\|\operatorname{Gram}(b')\|_{\rm op}/k\le1/k+\eta/d^2=o(1)$.
Also the scaled correlations of $b'_i,b'_j$ tend uniformly to zero
off another such set, and by (17.4) we may choose a common slowly
vanishing cutoff on those scaled correlations so that with high
probability every observed pair meets it.

For pairs meeting that correlation cutoff, the probability of both
heights in $[0,1]$ is $(1+o(1))\mu^2/k^2$ uniformly, where
$\mu=1-e^{-1}$, by the two-variable density. On the fixed positive
fraction above, conditioning on these heights leaves variance at
least $1/2$ in $Z_i-Z_j$ by projection, since $w_i\perp b'_i$.
For small fixed $\xi$ the conditional probability of an absolute
difference at most $\xi$ is then at most $1/2$. Consequently the
expected number of ordered pairs meeting the correlation cutoff
with both heights in the interval and $|Z_i-Z_j|\le\xi$ is at
most $(1-c_0)\mu^2$ for some $c_0>0$. If the asserted event vanished
along a subsequence this count would converge in law to $N(N-1)$
with $N$ Poisson of mean $\mu$, contradicting the lower bound on
expectations from truncating this nonnegative count.

Select such a pair measurably and orient it with $Z_j-Z_i>\xi$.
Update $U$ to $aU+\sqrt{1-a^2}U'$ for independent standard $U'$
and $a=e^{-1/d^2}$. The selected marks change by $o_P(1)$ since
$\max|Z_i|=O_P(d)$ before updating and the selected fresh coordinates
have standard normal marginals. With probability bounded below the
new heights of $i,j$ are both above a fixed $H$, with $i$ higher
by an amount in $(0,\epsilon\xi/4)$, and all others below $H$.
Indeed choose $H$ large enough that on a subset of the selecting
event of probability bounded below, the conditional probability
that **any** updated label exceeds $H$ is at most $1/2$, using
stationarity and the union bound $C e^{-H}$. First keep only starting
labels above $-M$. At fixed $M$ their number is tight, and given
the start their standardized innovations are within $o_P(1)$ in
total variation of independent normals by (17.4), continuity of
fixed dimensional Gaussian densities and truncation of the count.
Thus the other retained labels stay below $H$ with conditional
probability at least $1/2-o_P(1)$ under independent innovations.
The two selected heights have bounded initial values and individual
innovation standard deviations tending to $\sqrt2$ in scaled units,
so their required open event has a uniform positive probability
independent of $M$. The cost of an omitted label crossing $H$ tends
to zero as $M\to\infty$ after $k\to\infty$, by reversibility. An upper bound is obtained by multiplying the single-label upper tail at $H$ by $k$ and by the
conditional probability of falling below $-M$ starting at $H$.
The latter tends to zero in these limits. This proves the assertion.
On that event the $T$ score of $j$ exceeds that of $i$, contradicting
the agreement of winners at the updated standard input.

Thus $d\sqrt{1-c^2}\to0$. If $c\to-1$ on a subsequence the top two
$U$ labels have reversed $T$ order with probability bounded below.
Indeed at any compact window the maximum absolute $Z_i$ seen there
is tight by independence within each label and a union bound, and
with positive limiting probability the top two lie in that window
with a gap bounded below. At $c=-1$ reversal is immediate. Hence
$c\to1$ and (C20) follows.

For the centered normalized linear winner this implies that the
scaled maximum of its own scores has the Gumbel limit since at each fixed
height the summed differences of exceedance events are $o(1)$ by
Lu's Lemma 16.1 and (C20). Therefore its own $\eta$ tends to zero
by the maximum comparison. Under (W), (C1) excludes any sequence
of violations or nonsimplex ties. The argument allows fractional
choices supported on maximizers, with ties absent under (W) for
large $k$.

### Cyclic spectra and attempted counterexamples

Number the labels modulo $k$. A symmetric circulant $R$ in the
row-sum convention is specified by real eigenvalues
$\lambda_h=\lambda_{-h}\ge0$, $\lambda_0=1$, $\sum_h\lambda_h=k$.
This parametrization is exact by diagonalization in the orthonormal
characters. Taking the positive square root on the nonconstant
space realizes each such covariance with the cyclic action. We have
\[
 z_{0j}=\frac{d^2}{k}\sum_{h=0}^{k-1}(\lambda_h-1)e^{2\pi i h j/k},
 \qquad
 \eta^2=\frac{d^4}{k^2}\sum_h(\lambda_h-1)^2 .                     \tag{C21}
\]
Thus bounded Fourier sums in the first formula after scaling, at
every nonzero lag, suffice for the exact comparison for linear
winners. The same test on a fit suffices for arbitrary cyclic rules.

* Delete any nonempty sign-closed set of $m=o(k/d^2)$ nonzero
  frequencies, scaling remaining nonconstant eigenvalues to
  $(k-1)/(k-1-m)$. The largest scaled correlation is at most
  $2md^2/k=o(1)$. By (C1) the relative loss is asymptotic to
  $r(1-r)d^4m(k-1)/(2(1+r)^2 k^2(k-1-m))$.
* For even $k$, scores in antipodal pairs $T_{i+k/2}=-T_i$, independent
  over the first half, give a cyclic rule. Centering, scaling and
  adding the dummy gives $\lambda_0=1$, eigenvalue $2(1-1/k)$
  at odd frequencies and zero at other even frequencies. These violate
  (W) but lose by $(\alpha^2(1-r)+o(1))/k$ in relative terms by
  [the paired comparison (1)](PAIRED_SIMPLEX.md). The obstruction
  to a uniform gap for missing representations is already cyclic.
* A positive, localized alternative is to set $R_{0,\pm1}=t$ and
  all other off-diagonals to $-2t/(k-3)$ with $0<t<1/2$ fixed.
  Its nonconstant eigenvalues are
  $1+2t\cos(2\pi h/k)+2t(1+2\cos(2\pi h/k))/(k-3)$, positive
  eventually. Here $\eta\to0$ and (W) fails. Thus the Fourier mean square test alone leaves even a fixed number
  of exceptional lags to analyze. EC now handles this example and
  the same degree test on a nonlinear fit.

### A bounded number of correlated neighbors

In fact the last candidate also loses. We give an analytic test
outside (W) that includes any nonempty sign-closed set of
nonzero cyclic lags of equal weight, of bounded cardinality.

Let $G$ be a vertex-transitive simple graph of fixed degree $D\ge1$
with adjacency matrix $A$. Take linear winners with correlation
matrix $I_k+tA$, assumed positive semidefinite, with $t$ in a compact
subinterval of either $(-1,0)$ or $(0,1)$. Write
$h^2=(1-t)/(1+t)$, $q=\bar\Phi(hd)$. Then
\[
 1-S(I_k+tA)/s\ \sim\
 \begin{cases}
 D\alpha^2(1-r)/k,&t<0,\\
 D(1+t)(1-\alpha)\Gamma(\alpha+h^2)q/\Gamma(\alpha),&t>0 .
 \end{cases}                                                       \tag{C22}
\]
Here $S$ denotes the two-column agreement, also before the row-sum
normalization. In the example with two adjacent lags above, adding
common noise of variance $2t/(k-3)$ and rescaling gives precisely
this graph model with parameter $(t+2t/(k-3))/(1+2t/(k-3))$.

To prove (C22), pin the same winner in both columns at
$x=d+u/d,\ y=d+v/d$, and put $a=e^{-u}, b=e^{-v}$,
$F=\Phi_r(x,y)$ for the bivariate normal cdf. Call the $D$ neighbors
the near set and the other $k-1-D$ labels the far set. The latter
are independent of the two winner pins. Write $P$ for their joint
survival probability and $P_*$ for the probability of survival of
both sets conditional on the pins. Let $J_c(x,y)$ denote a joint
upper tail of correlation $c$. On compact scaled heights we have,
with $\tau=q+1/k$,
\[
\begin{split}
 P-F^{k-1-D}
 &=e^{-a-b}\left(\frac{kD}2+O(1)\right)
       [J_t(x,x)-J_0(x,x)+J_t(y,y)-J_0(y,y)\\
 &\hspace{42mm}+2J_{rt}(x,y)-2J_0(x,y)]+o(\tau),\\
 P-P_*&=e^{-a-b}D(\bar\Phi(hx)+\bar\Phi(hy))+o(\tau).
\end{split}                                                       \tag{C23}
\]
For the first line interpolate the far covariance by replacing $t$
by $\theta t$, $0\le\theta<1$. Every far edge contributes the two
same-column and two opposite-column bivariate densities times the
correlation derivatives and the remaining conditional survival
probability, by the rectangle differentiation used in (C3). Integrated
without the survival factor these are precisely the four tail
differences, also in absolute value after taking absolute values
term by term. Their sum over edges is $O(\tau)$ by the two-entry
bounds in [(3) and the following estimates](PAIRED_SIMPLEX.md).
In particular the unconditioned survival for this graph or any
deletion of boundedly many labels tends uniformly to $e^{-a-b}$.

For positive $t$ the opposite-column integrals are $o(\tau)$ in total.
After a same-column pair pin the other coordinates at those two
vertices have means $r$ times the pinned height. Each other site has
conditional means at most $(2\theta t/(1+\theta t))d+O(1/d)$.
All these coefficients are bounded away from one. Delete the finitely
many affected sites and use the preceding unconditioned limit on the
rest. For negative $t$ restrict first to $\theta\le\epsilon$ with a
fixed sufficiently small $\epsilon>0$. At zero the only nonzero
regression coefficients for the remaining sites are $r$ at partner
coordinates, so the same reasoning works for either column pattern
by continuity, uniformly for small $\epsilon$. The remaining integral
is negligible by the joint tail at a fixed negative correlation.
This proves the first line even at a singular endpoint by continuity.

For the second, a neighbor's conditional exceedance probability in
the first column is $\bar\Phi(hx)$ and likewise in the second.
For negative $t$ their sum is $o(1/k)$. For positive $t$ their
pairwise intersections are $o(q)$ since after conditioning distinct
neighbors have within-column correlation at most $t/(1+t)$, with
cross-column correlations multiplied by $r$ and own correlation $r$.
Use the Gaussian sum bound. Given a single such exceedance the far
survival probability tends to $e^{-a-b}$. Indeed its exceeding height
is $d+O_P(1/d)$ by the normal overshoot estimate. Conditional on it
and the two winner pins any adjacent far label has conditional mean
at most $(t/(1+t))d+O_P(1/d)$ in either column, by regression.
The remaining far labels are independent of these pins. This proves
(C23).

For integration, the absolute differences in (C23) and
$F^{k-1-D}-F^{k-1}$ are bounded for $\min(x,y)\ge0$ by
\[
 C\tau\exp[C(u_-+v_-)-c(e^{u_-/2}+e^{v_-/2})].
\]
Indeed in every density or neighbor estimate retain an independent
set of at least $c_D k$ far vertices away from the pins and their
neighbors, obtained greedily. This gives the exponential cutoff by
Mills' bounds. The tail differences are bounded as in the paired
proof before (4), and $1-F^D\le D(\bar\Phi(x)+\bar\Phi(y))$.
For either height negative the independent set gives exponential
decay in $k$ against at most polynomial integrated costs. Integrate
$P_*-F^{k-1}$ against $k\varphi_r(x,y)/(sd^2)$ in $du\,dv$.
For positive $t$ this gives, divided by $Dq$, the limiting expression
$(1+t)\mathbb E a^{1+h^2}-2\mathbb E a^{h^2}$ with $a$ gamma of
shape $\alpha$ and rate one, up to $o(1)$ as in the paired proof.
For negative $t$ the expression after division by $D/k$ is
$\mathbb E[a+b-(a+b)^2/2]$ for two independent such variables.
These give (C22). Formula (C22) concerns linear winners only.

## Scope and evidence

These are analytic tests. TC does not control arbitrary systems of
large positive or negative entries on a vanishing fraction of pairs.
The [exceptional-neighborhood argument](TRANSITIVE_CLUSTERS.md)
proves both the agreement deficit and the conditional ordering bound
up to a positive power of the label count in degree. Larger degrees
remain open. No general counterexample or solution of Question 40.4
is claimed. This is a
written internal argument using the cited preprint inputs, without
external review, formal verification or a numerical threshold.
