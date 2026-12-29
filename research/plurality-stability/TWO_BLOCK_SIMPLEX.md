# Gaussian noise stability with two exchangeable blocks

Let $k=2n$, $n\ge2$, and give the labels signs $\epsilon_i=\pm1$,
$n$ of each sign. Let $G=(S_n\times S_n)\rtimes S_2$ act on the labels
and orthogonally on any finite dimensional real space $H$. Write $\chi$
for the character of block exchange, so $\epsilon_{gi}=\chi(g)\epsilon_i$.
A rule is a measurable probability vector $f(W)$ with $W$ standard
Gaussian in $H$ and $f(gW)=gf(W)$ almost surely. Thus each coordinate
has mean $1/k$. Write $T_r$ for Gaussian noise of correlation $r$,
$S(f)=\sum_i\langle f_i,T_r f_i\rangle$ and $s=s_k(r)$ for the stability
of the largest of $k$ independent normal scores.

**TB1. Local comparison.** At every fixed $k$ as above and $0<r<1$,
the signed interface form on $G$-invariant speeds in the simplex space
has a strictly positive gap. This holds also with unused coordinates
on which $G$ acts trivially. In each such fixed dimension the simplex
beats every sufficiently close distinct equivariant rule, by at least
a positive constant times squared disagreement.

**TB2. Global comparison.** For each fixed $0<r<1$ there is $k_0(r)$
such that for every even $k\ge k_0(r)$ and **every** orthogonal input
representation,
\[
                         S(f)\le s .
\]
Equality holds exactly for the rules obtained by an equivariant isometric
embedding of $\mathbf1^\perp$ in $H$ and taking the largest projected
coordinate, up to null sets. In particular the bound is strict when
such an embedding is impossible. The threshold is ineffective.
Equation (28) below gives a quantitative version.

**TB3. Voting.** For such fixed $k,r$, every sequence of rules equivariant
under simultaneous relabeling by $G$ with vanishing low-degree influences
satisfies the limiting plurality bound. The extremizing sequences admit
separate real voter weights for the within-block scores and the block
contrast, as specified below.

These are written internal arguments. The global proof uses results from
[ZeHua Lu, *Symmetry Breaking and Phase Transitions in Gaussian Noise Stability*, v1](https://arxiv.org/pdf/2612.31389),
especially §§5, 9–10, 16 and the method of §22. Theorem 22.1 there
requires a single orbit of unordered pairs. Here there are two. This
answers the two-block case of Question 40.4. Other transitive groups
remain outside the conclusion.

## The local inequality

Use (S1)–(S4) and (S86)–(S87) of
[the signed interface proof](SIMPLEX_INTERFACE_SYMMETRY.md).
The orbit of an unordered equal bipartition is $S_k/G$. Pullback along
the map from $n$-subsets forgetting which block came first embeds its
function space in the Johnson module. By
[Iglesias and Natale, Theorem 1, p. 6](https://arxiv.org/pdf/1912.09243#page=6)
the latter has shapes $(k-p,p)$, $0\le p\le n$. Equivalently, multiply
the two one-row characters by the horizontal Pieri rule. Any irreducible
with a $G$-fixed vector is a quotient of the orbit module by sending the
point masses to its translates. The standard space has no such vector
by transitivity, and the trivial representation is absent by the signed
facet action. Thus (S87) gives the asserted gap, with the same constant
as in that formula. This argument concerns the active action, including
tensoring by a trivial action only.

One can see the reduction directly. A within-block transposition fixes
its facet pointwise and reverses the speed, so these speeds vanish.
Orient the cross facets from plus to minus. On one of them the speed
$h$ has zero average under permutations of the untied coordinates,
since a block exchange swapping the tied labels acts there by such a
permutation and negates $h$. In the row of the interaction, for each
third label just one adjacent cross facet survives. Transport by the
within-block transposition gives coefficient $+1$ and the kernel $M_l$
of (S85), since the two tied coordinates agree. The self coefficient is
two. This is precisely (S49), so (S86) also suffices without branching.

For clarity, the passage to measurable rules uses the normal flux argument
[(B11)–(B14)](POSITIVE_CORRELATION_CONTINUATION.md#an-interface-gap-implies-a-uniform-measurable-local-comparison)
with the reference simplex fixed. Indeed if the positive linear loss
$L$ tends to zero along a violating sequence approaching that simplex,
the transfers from its winner $i$ to $j$ are $1_{C_i}f_j\in[0,1]$.
Their normal integrals divided by $\sqrt{L/r}$ transform equivariantly.
The plane bounds and weighted tightness in that proof apply unchanged
in fixed dimension with trivial spectators (the scores ignore them,
and the Gaussian tangential weights remain integrable). The weak limit
of the antisymmetric flux is therefore invariant. No moment alignment
is needed. By (B7) and the gap, $B_r\le(1-\delta)A_r$ there for some
$\delta>0$. Equations (B13)–(B14) give limiting quadratic recovery at
most $2(1-\delta)L$ in ratio, whereas full recovery would require $2L$.
The margin estimate (B5) bounds $L$ below by a constant times squared
disagreement. This proves TB1. For a general spectator action, active
types can couple to spectator types. The following proof treats such
actions directly for large $k$.

## Why the block contrast must be fitted

Write
\[
 d=\bar\Phi^{-1}(1/k),\quad \sigma=\sqrt{1-r^2},\quad
 \alpha=(1+r)^{-1},\quad\beta=r\alpha,\quad
 \delta=1-2\beta,\quad G_0=\Gamma(\alpha),\quad
 c_k=e^{\beta d^2}/(k\sigma).
\]
Here $\Phi,\bar\Phi,\phi$ are the standard normal cdf, upper tail and
density, and $\phi_\sigma$ has deviation $\sigma$. We use $s\sim c_kG_0^2$
and the small-set bound (Lu (5.2), (5.4)). In particular a transitive
transfer of total mass $b$, equally distributed by source and by target,
has signed difference of squared $T_{\sqrt r}$ norm at most
$4kJ_r(b/k)\le C s b^{1+\delta}$, where $J_r(p)$ is the joint upper
tail of two $r$-correlated normals at marginal mass $p$. All constants
below may depend on fixed $r$.

Let $E=\{\mathbf1,\epsilon\}^\perp$. In the label representation there
are now **two** nonconstant summands, $E$ and $\mathbb R\epsilon$.
For any isometric intertwiner $A:E\to H$ and vector $b\in H$ transforming
by $\chi$, use scores
\[
 T_i=\langle A P_E e_i,W\rangle+N_0/\sqrt{k}
                    +\epsilon_i\langle b,W\rangle,\qquad
 I=\arg\max_i T_i,\qquad C_i=1_{\{I=i\}}.                         \tag{1}
\]
The independent standard normal $N_0$ is common and immaterial to decisions.
The spaces are orthogonal since the within-block permutations have no
fixed vector on $E$. Set $a=|b|$, $\lambda=d^2a^2$, $\lambda_*=d^2/k$.
The regular simplex has $\lambda=\lambda_*$. Both the missing contrast
($a=0$) and a contrast larger than the simplex one must be allowed.
For independent standard $X_i$ we can realize (1) as
\[
 T_i=X_i+\epsilon_i\tau/d,\quad
 U=k^{-1/2}\sum_i\epsilon_i X_i,\quad
 \tau=d(\langle b,W\rangle-U/\sqrt{k}).                            \tag{2}
\]
Here $U$ is a new independent dummy normal transforming by $\chi$.
The variables besides $X$ are denoted by $Z$, namely the Gaussian on
$(AE)^\perp$ in $H$. In these coordinates $f,C$ ignore $U,N_0$.

We will prove two estimates along sequences $k\to\infty$.
First, uniformly as $\lambda\to0$,
\[
 1-S(C)/s=\left(\tfrac12\alpha^2r(1-r)+o(1)\right)
                       (\lambda-\lambda_*)^2.                    \tag{3}
\]
Second, after fitting $(A,b)$ to a sequence with $S(f)/s\to1$, put
$D=f-C$ and use the provisional scores
\[
 h_i(T)=\Pr\{i\text{ wins }rT+\sigma N\mid T\},\quad
 J=s^{-1}E\sum_{j\ne I}f_j(h_I-h_j),\qquad Q=\|T_{\sqrt r}D\|_2^2,   \tag{4}
\]
where $N$ has independent standard entries. The actual conditional
probabilities are $\widehat h_i=T_r C_i$. We will obtain
\[
 \begin{split}
 Q&\le(2r+o(1))sJ,\\
 |E\langle D,\widehat h-h\rangle|&=o(s|\lambda-\lambda_*|\sqrt J).
 \end{split}                                                     \tag{5}
\]
A bound with zero right side means exact vanishing there.
The first estimate in (5) needs the free choice of $b$. The second
needs cancellation at a cross-block tie. An unquantified approximation
of the conditional probabilities would swamp (3) for small deviations.

## Differentiation with one Gaussian contrast removed

Here are details of the smoothness estimates used twice below.
Take one or two columns of Gaussian rows, independent across labels
before conditioning, with unit variances and, in two columns, correlation
$r$. Condition each signed sum $k^{-1/2}\sum_i\epsilon_i N_i$ to be
zero. This projects each column off $\epsilon$. Allow a common fixed
noise deviation $\sigma$ instead of one by rescaling. Add fixed drifts
and shifts $\epsilon_i p/d$ (and $\epsilon_i q/d$ in column two).
For a specified label to win in each column, integrate over its winning
heights, pinning its row at these heights minus the drifts and shifts.
All remaining entries have upper bounds.

We detail the bounds for any fixed derivative order $j\le 6$ and all
sufficiently large $k$.

* At fixed winning heights, differentiation in the shifts produces terms
  with at most $j$ further scalar entries pinned at their upper bounds.
  The density of all pins under conditioning is multiplied by the
  conditional probability of the remaining inequalities and by a factor
  bounded by $C_j d^{-a}(1+\sum |z|/d)^j$, where $a$ counts the
  additional pins and $z$ runs over all pinned noise values. For each ordered list of extra pins only boundedly many
  terms occur. To see this, condition on the pins. Their covariance is
  a bounded-size principal submatrix with least eigenvalue bounded below,
  since projection changes its entries by $O(1/k)$. The conditional
  mean of every remaining entry is linear in them with bounded
  coefficients. Subtract this mean. Differentiating a remaining cdf in
  a threshold pins one more coordinate with coefficient $O(1/d)$.
  Differentiating the pin density gives a linear factor of size
  $O(\sum |z|/d)$, and further polynomial derivatives obey the same
  bound with the added constant. This induction uses actual original
  pin values, undoing the conditional centering at each step. The cdf
  derivative follows by one-dimensional conditioning and continuity
  since all remaining scalar variances after these pins are positive.
  Thus singularity of the full Gaussian causes no boundary term.
* The joint density with remaining inequalities is bounded by $C_j$
  times the **unconditioned** pin density times the square root of the
  product of the unconditioned row probabilities on completely unpinned
  rows. Indeed, retain the half of those rows with smallest probabilities
  (round up) and release the rest. The released rows give a uniformly
  bounded density for the normalized signed sums, while their original
  density at zero is bounded below. Ignore other constraints on
  partially pinned rows. This proves the bound by disintegration.
* Integrating the winning densities and bounding extra Gaussian densities
  times any fixed powers by constants gives a crude $C_j k^j$ bound
  per specified winner, uniform even in arbitrary drifts. It also
  justifies differentiating under the height integrals locally in the
  shifts, using translated Gaussian envelopes. With thresholds of order
  $d$ the polynomial factor above is bounded.

### Stability of the fitted family

Let $F_k(p,q)$ be agreement divided by $s$ for the two projected columns
with shifts as above, no other drifts and deviation one. On compact sets,
with derivatives through order four,
\[
 F_k(p,q)\ \longrightarrow\
 F(p,q)=\frac{\cosh(\alpha(p+q))}{(\cosh p\cosh q)^\alpha}.         \tag{6}
\]
Moreover the derivatives through order five are bounded on the whole
plane by $C\exp(C(|p|+|q|))$, uniformly for large $k$.

To check these assertions, use heights $d+u/d,d+v/d$. For a winner of
sign $b_1$, the unconditioned bivariate density including the height Jacobian, times
$k/s$, tends to $G_0^{-2}e^{-\alpha(u+v-b_1(p+q))}$ by the normal density
formula and Mills' ratio. It is bounded by a constant times this
exponential, since the remaining quadratic exponent is nonpositive.
Conditionally on the winning row, the remaining rows are iid normals
with their signed average subtracted and the necessary mean of order
$O(d/k)$ added on compact sets. Their maximum perturbation is
$o_P(1/d)$. The unprojected probability of the two maximum constraints
tends to $\exp(-e^{-u}\cosh p-e^{-v}\cosh q)$ by independence of rows,
Mills' ratio and the $o(1/k)$ simultaneous tail in one row (bound by
the tail of the standardized sum). Continuity gives the same limit
after projection. Conditioning the winning density itself changes its
ratio by $1+o(1)$. Integration and averaging the two signs gives (6).

For domination, restrict first to $|p|,|q|\le d^2$. If either height is
negative, at least a fixed proportion of rows in that column have
nonpositive thresholds, giving $Ce^{-ck}$ by the product bound above.
The remaining integrated factors cost at most a polynomial in $k$.
Otherwise each newly pinned row, including its sum over labels, costs
at most $C(e^{-u+|p|}+e^{-v+|q|})$, using
$k\phi(d+t/d)/d\le Ce^{-t}$. A second pin in that row costs a bounded
conditional density. The polynomial in the pin estimate costs at most
$C(1+|u|+|v|)^j$. For $-d^2\le u\le0$, even just the block with favorable
shift gives a product bound $\exp(-c e^{|u|/2})$ by Mills' ratio. Use
the geometric mean of the two column bounds to get both cutoffs.
This proves integrable domination with the stated exponential growth.
Outside the shift box the crude polynomial bound suffices since
$d^2\sim2\log k$. Uniform bounds through order five give the derivative
convergence by compactness, identifying every limit from the values.

For standard $r$-correlated $(L,L')$, $S(C)/s=E F_k(\sqrt\lambda L,
\sqrt\lambda L')=:P_k(\lambda)$. Its first two derivatives are given
by inserting respectively $\mathcal L$ and $\mathcal L^2$ on $F_k$,
where $\mathcal L=(\partial_{pp}+2r\partial_{pq}+\partial_{qq})/2$.
Gaussian integration by parts and the bounds just proved justify this
also by right limits at zero. At $\lambda_*$ the derivative vanishes
**exactly**. In the full independent two-column Gaussian, varying the
variance along any unit direction, keeping the correlation, defines
a derivative linear in the covariance perturbation by differentiating
the density. On $\mathbf1^\perp$ the permutation-invariant derivative
is proportional to trace (equal diagonal and equal off-diagonal).
Scaling that entire space does not change the decisions, so it is zero.
The direction here is $\epsilon/\sqrt k$.

By (6), $P_k''(\lambda)\to\mathcal L^2 F(0,0)=-\alpha^2r(1-r)$
whenever $\lambda\to0$. For instance the degree-four contribution to
$E F(\sqrt\lambda L,\sqrt\lambda L')$ divided by $\lambda^2$ is
$\alpha^2/2+\alpha/2+\alpha^2(1+r^2/2)-\alpha^2-\alpha$.
Taylor's formula gives (3), including arbitrarily small differences.
In particular for some fixed small $\lambda_0>0$ the second derivative
is bounded above by a negative constant throughout $[0,\lambda_0]$
for all sufficiently large $k$, by the same convergence at zero.

## Locating and fitting the scores

We give the reduction for distant competitors since the block contrast
may be absent from the input. Take any
sequence with $\liminf S(f)/s\ge1$. The first part of Lu's Lemma 22.2
through (22.4) uses only transitivity. More explicitly, put
$p=1/k$, $J_0=J_r(p)$, $a_k^2=S(f)/(kJ_0)$,
$\mathcal S_i=pT_r f_i/(\alpha J_0 a_k)$ and draw $B$ from $f(W)$.
All cell energies are $J_0 a_k^2$, and $a_k$ stays bounded away from
zero by (5.2) of Lu. Along any subsequence with $a_k\to a_*$,
Lu's Theorem 9.1 applied to one cell and transitivity give on a further
subsequence $k\Pr(\mathcal S_i>v)\to b_0 v^{-1/\beta}$, $0\le b_0\le1$.
Indeed $\mathcal S_i$ is the score in that theorem divided by its root energy
in the theorem's normalization. Theorem 10.3 at each fixed level,
with the tail bound (9.5) for integration, gives
\[
 a_*/\alpha=\lim E\mathcal S_B\le\limsup E\max_i \mathcal S_i\le b_0^\beta G_0\le G_0 .
\]
Thus $S(f)/s\to1$, $b_0=1$, and $E(\max_i \mathcal S_i-\mathcal S_B)\to0$.
Tail convergence is locally uniform by monotonicity. These are precisely
the hypotheses of Lu's Lemma 16.2. Choose a minimizing normal for one
label and transport it. All its stabilizer images give half-spaces
differing by $o(1/k)$ by (16.6) at one and transitivity. Lemma 16.1
makes their directions uniformly $o(1/d)$ apart. Normalizing the
stabilizer average and transporting yields equivariant unit vectors
$u_i$ with, at every fixed $v>0$,
\[
 \sum_i\Pr\big(\{\mathcal S_i>v\}\triangle
       \{(k\bar\Phi(\langle u_i,W\rangle))^{-\beta}>v\}\big)\to0.  \tag{7}
\]
The two maxima have expectations differing by $o(1)$ by the same
integration argument and a union bound for the power scores.

A commuting symmetric matrix has three entries (diagonal, same block,
opposite block), hence is scalar on each of $\mathbf1,\epsilon,E$.
Applying this to the Gram matrix of the $u_i$ gives the joint law
\[
 \langle u_i,W\rangle =
 l(X_i-\bar X_{\mathrm{block}(i)})+cL_0+\epsilon_i hL_1,\qquad
 l^2(1-2/k)+c^2+h^2=1,
\]
in distribution, with independent normals and nonnegative coefficients.
For $l>0$ the centered part comes from an actual isometric intertwiner
$A$ by dividing the restriction of the column map by $l$.

In fact $d^2(c^2+h^2)\to0$. If it diverges along a subsequence,
the maximum minus $d$, multiplied by $d$, tends to $-\infty$ in
probability by the iid maximum law and $d^2(1-l)\gg d(c+h)$.
If $dc\to C_0$, $dh\to C_1$ are finite, the limiting maximum power
score has expectation
\[
 G_0 E\left[\left(e^{C_0L_0-(C_0^2+C_1^2)/2}
                          \cosh(C_1L_1)\right)^\beta\right].
\]
Indeed the two independent block maxima at scale $d+x/d$ have limiting
cdf $\exp(-e^{-x}/2)$ each, and their empirical means are negligible
on that scale. Condition on the common variables and use Mills' ratio.
The union tail bound gives uniform integrability also in the divergent
case. The positive variable inside the power has mean one, so equality
requires $C_0=C_1=0$ by strict concavity and independence.

Consequently $l>0$ eventually. Couple the iid scores to $A$ as in (2).
Their maximum coordinatewise discrepancy from the projections, times
$d$, is $o_P(1)$, by the displayed law and $\max |X_i|=O_P(d)$.
The top two iid power scores have a positive limiting gap almost surely
by the first two uniform order statistics. On a fine finite grid of
positive thresholds covering these two with arbitrarily high probability,
(7) and $E(\max_i \mathcal S_i-\mathcal S_B)\to0$ now imply $\Pr(B\ne\arg\max X_i)\to0$.
The same is true with the block means removed.

For the fit, minimize over all $A$ and all $\chi$-vectors $b$ with
$d^2|b|^2\le\lambda_0$ the continuous nonnegative objective
\[
 E\left[w(T_I)-\sum_i f_iw(T_i)\right],\qquad
 w(x)=\bar\Phi((d-rx)/\sigma).                                    \tag{8}
\]
The parameter sets are compact for each input. The preceding choice with $b=0$
gives $o(s)$ since
$w(d+u/d)/s\to e^{\beta u}/(\alpha G_0^2)$ locally uniformly and
$w(d+u/d)/s\le C e^{\beta u}$ everywhere (integrate the density bound
for $w'$). The same bound yields uniform integrability over the fit
ball by (2), Gaussian exponential moments, and
$\Pr\{d(\max X_i-d)>u\}\le C e^{-u}$ for $u\ge0$.
Along any subsequence with $\lambda$ converging in that ball the two
largest shifted scores have a strictly positive limiting scaled gap,
by conditioning on the independent contrast and using the first two
order statistics in each block. Hence all minimizers satisfy
$e:=E(1-f_I)\to0$. The small-set bound for $D$ gives $Q=o(s)$,
so $S(C)/s\to1$ by the triangle inequality. Strict concavity on the
chosen interval after (6) forces $\lambda\to0$. In particular the fit
is interior even if the $\chi$-space is zero.

Differentiate (8) in $b$ and in rotations from $AE$ to other equivalent
copies. Ties are null and $w'$ is bounded. For the vector
$z_i=E[D_i w'(T_i)Z]$ this gives
\[
                               z_i=\bar z.                         \tag{9}
\]
Indeed the column map is equivariant. Its restriction to the sign line
vanishes by variations in $b$, and its restriction to $E$, if nonzero,
is a multiple of an isometry by the three-entry Gram matrix. Rotating
$A$ toward that isometry would have nonzero derivative. Also
$E[D_i w'(T_i)U]=0$ by independence. This last dummy direction lets us
use independent-coordinate smoothing despite the missing block means.

## Cost and conditional probabilities

Use $u=d(T_I-d)$, $v=d(T_I-T_j)$ and $g_{Ij}=G_0(h_I-h_j)/s$.
We need estimates both under the original Gaussian and with a pair of
scores fixed near a tie. Below, $C,c>0$ may change from line to line.
We call a probability superpolynomially small if it is $O_B(k^{-B})$
for every fixed $B$.

Here are useful high probability conditions on the raw iid $X$.
They may be imposed on all but any specified two coordinates, with
unchanged estimates after inserting arbitrary values there. Choose
$\eta>0$ small with $r(1+\eta)<1$, and $\eta_1>0$ sufficiently small.
Write $p_l(t)=\bar\Phi((d+t/d-rX_l)/\sigma)$.
Outside a superpolynomially small event the following hold.

* At most $2+\sqrt{\log k}$ entries exceed $(1+\eta)d$. On the lower
  entries $\sum p_l(0)\le3$.
* For integers $0\le L\le\eta_1 d^2$, even after deleting any eight
  entries, $\sum p_l(-L)\ge c e^{L/2}$.

For the first count use the binomial union bound with mean $k^{-c}$.
For both sums truncate to $X_l\le(1+\eta)d$. Individual summands there
are $O(k^{-c})$ for the whole grid. Their expected sum before truncation
is $(k-O(1))\bar\Phi(d-L/d)\ge c e^{L/2}$ by Mills' bounds and is at
most one at $L=0$. Truncation costs $O(k^{-c})$. Bernstein's inequality,
using variance at most the maximum summand times the mean, proves both
claims with room for the insertions and deletions. We refer to these two estimates as the
exceedance bounds.

For all $T$, $g_{Ij}\ge c\min(1,v)/(ks)$. Under the exceedance bounds with
$u\ge-d^2/2$, $|\tau|\le d^2$ we have the stronger estimate
\[
 g_{Ij}\ge c\exp(-C(u_-+|\tau|))\min(1,v),\qquad u_-=\max(-u,0).
                                                                    \tag{10}
\]
Indeed, for $Y=rT+\sigma N$, exchanging the two noisy coordinates gives
\[
 h_I-h_j=E\big[1_{\{I\text{ wins }Y\}}
       (1-e^{-rv(Y_I-Y_j)/(\sigma^2 d)})\mid T\big].                \tag{11}
\]
Taking $N_I\ge d,N_j\le0$, all others $\le d$, gives the universal
bound. For (10) require $Y_I\ge y=\max(d+r|\tau|/d,rT_I+\zeta d)$,
$Y_j\le rT_j$ and the others $\le y$, with $0<\zeta<1-r$.
The product for the lower entries is bounded below by the first
exceedance bound and the uniform smallness of their tails at $d$.
The higher entries cost $o(1)$ in failure probability since their
means are at most $y-\zeta d$. The winning tail is at least
$c s e^{-C(u_-+|\tau|)}$ by Mills' estimates at
$((1-r)d+r(u_-+|\tau|)/d)/\sigma$. This proves (10).

For a fixed $T$ write $H_i(p)$ for the probability of winning with
drifts $rT_l$, shifts $\epsilon_l p/d$ and projected noise of deviation
$\sigma$ as in the differentiation argument. Then
\[
 \widehat h_i=E_L H_i(\sigma\sqrt\lambda L),\qquad
 h_i=E_L H_i(\sigma\sqrt{\lambda_*}L).                             \tag{12}
\]
Indeed the covariance of the unscaled fitted scores in (1) is
$I_k-\epsilon\epsilon^\top/k+a^2\epsilon\epsilon^\top$.
For $j=0,1,2,3$ the exceedance bounds give
\[
 |H_i^{(j)}(p)|/s
                 \le C\exp(\beta u+C|\tau|+C|p|).                 \tag{13}
\]
Here and below we use this bound for $u\ge-d^2/2$ and $|\tau|\le d^2$.
To verify it, integrate the pinned winner at height $d+t/d$.
Its density divided by $ds$ is at most
$C\exp(-\alpha t+\beta u+\alpha|p|)$, by expanding the normal
exponent about $(1-r)d$. This bound also absorbs the fixed powers of
its noise value divided by $d$ from differentiation, using the remaining
Gaussian square. For an extra pin with standardized threshold $z_l$,
the sum of $(1+|z_l|/d)^j\phi(z_l)/d$ is at most
$C(1+\sum_l\bar\Phi(z_l))$, by Mills' bounds up to $2d$ and the
Gaussian tail beyond. The remaining product absorbs all fixed powers
of this sum, leaving $\exp(-c\sum_l\bar\Phi(z_l))$ up to a constant
since only boundedly many entries were pinned. For
$t<-r|\tau|-|p|-1$ this gives at least double-exponential decay in
$-t-r|\tau|-|p|$ up to $\eta_1d^2$ by the second exceedance bound.
Beyond that cutoff use the resulting $\exp(-k^c)$ and integrate
the original Gaussian density times polynomial factors, costing only
a polynomial in $k$. Integration proves (13). In particular $h_I/s$
is bounded by the same envelope with $p=0$ up to a constant, and so is
\[
 R_i=\frac{\widehat h_i-h_i}{s(\lambda-\lambda_*)},                \tag{14}
\]
using the continuous divided difference, i.e. the average of
$\sigma^2 E_L H_i''(\sigma\sqrt x L)/(2s)$ between the two parameters.
Without the exceedance bounds these quantities are bounded by a fixed
polynomial in $k$ by the crude derivative estimate.

The unfavorable lower tail of $u$ is bounded for $0\le t\le d^2/2$
by $\Pr(u<-t)\le 2\exp(-c e^{t/2})$ since at least one block is shifted
up. Also $\tau$ is normal with variance $o(1)$ and
$u\le d(\max X_i-d)+|\tau|$. Thus the complement of the conditions
for (10) is superpolynomially small. On the full space write
$g_{Ij}\ge H\min(1,v)$, using the respective slopes above. Then
$H^{-1}$ has bounded moments of every fixed order. The envelope
$e^{\beta u+C|\tau|}$ has bounded moments up to some order strictly
above two because $2\beta<1$. These facts and $e\to0$ give $J\to0$,
using $h_I/s$ and Hölder. If $e_F=E\sum_{j:v>1} f_j$, Hölder with
the inverse slope gives $e_F\le C_\xi J^{1-\xi}$ for every fixed
$0<\xi<1$. Hence, taking $\xi$ small, the signed far transfer $D_F$
satisfies
\[
                  \|T_{\sqrt r}D_F\|_2^2\le C s e_F^{1+\delta}
                                      =o(sJ).                     \tag{15}
\]

## Integrating near ties with dependent scores

We give details of the change to Lu's pair test. Average uniformly over
ordered distinct $i,j$ and multiply by $k(k-1)$. Fix
$T_i=d+u/d$, $T_j=d+(u-v)/d$, $0<v\le1$. Keep the other raw normals
and $Z$ as integration variables with their original law. Solving (2)
for the two raw coordinates $x_i,x_j$ gives
\[
 \begin{split}
 \tau_0&=d\langle b,W\rangle-(d/k)\sum_{l\ne i,j}\epsilon_l X_l,\\
 (1-2/k)\tau&=\tau_0-
    [\epsilon_i(d^2+u)+\epsilon_j(d^2+u-v)]/k,\\
 x_i&=d+(u-\epsilon_i\tau)/d,\qquad
 x_j=d+(u-v-\epsilon_j\tau)/d .
 \end{split}                                                       \tag{16}
\]
The density in $du\,dv$ is
$D_k=k(k-1)\phi(x_i)\phi(x_j)/(d^2(1-2/k))$ times the indicator
$1_{\mathcal B}$ that every remaining $T_l\le T_i$. Below $D_k$ denotes
just the density factor **before** this indicator. All statements for
fixed heights refer to the unweighted remaining Gaussian law.

At fixed $u$ and $v\to0$, $\tau=o_P(1)$ and $D_k\to e^{-2u}$ in
$L^p$ for every fixed finite $p$, by (16). The indicator can be
replaced with error $o(1)$ in probability by that of
$\mathcal B_0=\{\max_{l\ne i,j}X_l\le d+u/d\}$ by continuity of the
limiting maximum. We claim, on $\mathcal B$,
\[
       g_{ij}/v\ \ge\ \beta e^{\beta u}-o_P(1),\qquad
                         R_i-R_j=o_P(1).                          \tag{17}
\]
Here a probabilistic inequality concerns the positive part of its
violation. For a fixed noisy height $d+t/d$ the sum of the remaining
conditional exceedance probabilities with shifts $\epsilon_l p/d$
tends in probability to $e^{-t}\cosh p$. Indeed for the raw $X_l$
the expectation has this limit by Mills' ratio and the variance is
$o(1)$ by the simultaneous tail with correlation $r^2$.
The maximum summand is $o_P(1)$ by the same second moment bound.
A monotone grid in each block gives local uniformity and allows the
$o_P(1)$ scaled shift $r\tau$. Hence the product of cdfs tends to
$\exp(-e^{-t}\cosh p)$.

For (11), take $p=0$, integrate the winning height over a compact
$t$-interval and restrict $|Y_j-rT_j|\le\sqrt d$. The last restriction
has probability tending to one. The margin divided by $d$ tends to
$1-r$, so the parenthesis in (11) **divided by $v$** tends to $\beta$.
The winning density divided by $ds$ tends to
$G_0^{-2} e^{-\alpha t+\beta u}$. Exhausting the line gives the first
claim since $\int e^{-\alpha t-e^{-t}}dt=G_0$.

For (12), pin the winning noise. As in (6), the centered remaining
noise can be coupled to iid noise with maximum difference $o_P(1/d)$
for bounded $t,p$ and typical $\tau$. The other near-tied label has
negligible noisy exceedance probability there. The preceding product
limit, squeezed at $t\pm o(1)$, therefore still holds. Integrating
with the tails from (13) gives for $l=i,j$ (the marginal pin
variance is $\sigma^2(1-1/k)$, whose density ratio to variance
$\sigma^2$ tends to one at noise values $O(d)$)
\[
       H_l(p)/s -
       \frac{e^{\beta u+\alpha\epsilon_l p}}{G_0(\cosh p)^\alpha}
                           \longrightarrow0
                    \quad\text{in probability on }\mathcal B .
\]
This holds locally uniformly through two derivatives by (13) through
order three (pass to almost sure subsequences on a countable dense set
and use compactness). The two limiting second derivatives at zero agree
even for opposite signs. The exponential bound in $p$ permits the
Gaussian average in (14) as both parameters go to zero. This proves
the second claim of (17).

### Uniform integration rule

We spell out the tail estimates, since the disagreements can be smaller
than any prescribed function of $k$. For a test $B_{ij}$ on $0<v\le1$
and $\Lambda>0$ put
\[
 {\cal R}_\Lambda(B)=E\sum_{j:0<v\le1}(B_{Ij}-\Lambda g_{Ij})_+ .
\]
On a piece at fixed $u$ where $D_k\le D_0$, $g_{ij}\ge h v$, assume
that for each $v$ the piece including $\mathcal B$ has probability
at most $P$, and the test restricted to the piece has $L^p$ norm
at most $M$, $p>2$. All bounds are independent of $v$.
With $z=\Lambda v$, the contribution per $du$ to
$\Lambda{\cal R}_\Lambda$ is bounded by
\[
             C_p D_0 M^2 P^{1-2/p}/h.                              \tag{18}
\]
Indeed integrate $\min(MP^{1-1/p},M^p/(hz)^{p-1})$ over $z>0$.
This is Lu's (22.17) with a varying density bound. In particular
on compact $u$-intervals with bounded $D_0,M,h^{-1}$ the large-$z$
tail is uniform and the small-$z$ part is bounded by a constant times
its length.

Here are two classes of tests for which (18) allows removal of the
cutoffs in $u,z$ as $k,\Lambda\to\infty$.

1. The constant one, $|R_i-R_j|$, and
   \[
   \frac{|w'(T_l)-w'(X_l)|}{ds}|Y_l|,\qquad
   \frac{w'(X_l)}{ds}\frac{|X_l|}{\sqrt k},\quad l=i,j,              \tag{19}
   \]
   where $Y_l$ is any unit linear functional of $Z$ or $U$.
2. With $c=\sqrt r$, let $\psi_i$ be equivariant functions of $X,Z$
   of squared norm $1/k$, and put $H_i^*=T_c\psi_i$. The test is
   \[
                      B_{ij}=G_0(H_j^*-H_i^*)/\sqrt s .            \tag{20}
   \]

We verify this also for (20), where taking values at the random raw
coordinates in (16) needs care. With $K_c$ the scalar Mehler kernel,
$N(x)=\|K_c(x,\cdot)\|_2=\sigma^{-1/2}\exp(\beta x^2/2)$, put
\[
 F_i(x)=\sqrt k\int K_c(x,y)\psi_i(y,X_{-i},Z)\,d\gamma(y)/N(x),
 \qquad V_i(x)=T_c^{(-i)}F_i(x).
\]
Thus $H_i^*|_{X_i=x}=N(x)V_i(x)/\sqrt k$.
Both $F_i$ and its first $x$ derivative have bounded $L^2$ norm, the
former at most one, by the normalized kernel inner product
$\exp(-r(x-y)^2/(2\sigma^2))$. Choose $c<a'<1$,
$p=1+(a')^{-2}$ and $\beta'=(a')^2/(1+(a')^2)<1/2$.
Writing $E_j$ for averaging $X_j$, for $b=0,1$ we have
\[
 \|E_j\partial_x^b V_i(x)\|_p\le C,\qquad
 \|\partial_y^h[(1-E_j)\partial_x^b V_i(x)]_{X_j=y}\|_p
 \le C k^{-1/2}(1+|y|)^h e^{\beta'y^2/2},\quad h=0,1.              \tag{21}
\]
Indeed $T_{c/a'}^{(-i)}\partial_x^b F_i$ has bounded gradient energy
by Hermite expansion. Invariance under the stabilizer of $i$ spreads
the $X_j$ derivative energy over at least $n-1$ coordinates. Poincaré
in $X_j$ yields $O(k^{-1/2})$ after centering in that variable. Apply
$T_{a'}$ in the other variables by Gaussian hypercontractivity, and
in $X_j$ by the scalar kernel norm or its derivative norm. This proves
(21), including the mixed derivative. The argument permits arbitrary
orthogonal actions on $Z$.

Split $\tau_0$ into bins $[l,l+1)$ for integers $l$. In each bin and
at each $u$ the two values in (16) range over intervals of length
$C/d$ with centers $x,y$ obtained by setting $\tau_0=l,v=0$.
Using (21) with the fundamental theorem of calculus in each variable
(value, two single integrals and a double integral) bounds the $L^p$
norm of the **supremum** over the rectangle in (20) by a constant times
\[
 e^{\beta(x^2-d^2)/2+C(|x|+|y|)/d}
       (1+k^{-1/2}e^{\beta' y^2/2}) + (x\leftrightarrow y).         \tag{22}
\]
This avoids conditioning the remaining variables on a value of $\tau_0$.
The same reasoning shows that on bounded $u,l$, as $v\to0$,
\[
 B_{ij}=e^{\beta u}\big(E_i V_j(d)-E_j V_i(d)\big)+o_{L^2}(1)      \tag{23}
\]
on the bins, since $\tau=o_P(1)$, $N(d)/\sqrt{ks}\to1/G_0$,
and $k^{-1/2}e^{\beta'd^2/2}=o(1)$. All estimates are uniform in
the ordered pair.

For completeness we justify the integrability of (18). In the bins
one may take
\[
 P\le C\exp(-c l^2)\min(1,2\Phi(d+u/d)^{n-2})^{1/2}
\]
by Cauchy–Schwarz, since $\tau_0$ is Gaussian of variance $o(1)$ and
one block is shifted up. The coefficient $c$ may be any fixed positive
constant for sufficiently large $k$, changing $C$. On failure of the exceedance bounds
one may also include a factor $O_B(k^{-B})$ by using Hölder with
smaller positive exponents. The bounds on the remaining raw coordinates
alone suffice here.

First use the crude slope $c/(ks)$. For either test class
$D_0 M^2/h\le k^{C_1} e^{-c_1(x^2+y^2)}$ with fixed $c_1>0$.
Indeed $D_0\le C k^2 e^{-(x^2+y^2)/2+C(|x|+|y|)/d}$, and in
(22) each squared exponent coefficient is strictly below $1/2$.
For (19) use the crude polynomial bounds and the Gaussian moments
of $Z$ functionals and of the remaining sum in $U$, allowing a
polynomial in $|x|+|y|$. The integral of the Gaussian factor in $u$
is $O(d)$ uniformly in $l$ by (16). This disposes of failure of the exceedance bounds,
$|l|>d^2/4$, and $u<-d^2/2$ (use the block maximum bound).
For $|l|\le d^2/4$ and $u>Kd^2$ the same Gaussian estimate costs
$o(1)$ on taking $K$ sufficiently large.

In the remaining region $|\tau|\le |l|+C_K$, and
\[
 D_0\le C_K\exp(-2u-u^2/d^2+C_K|l|).
\]
Use (10). For (19) and the other first-class tests,
$M\le C_K\exp(\beta u_++C_K|l|)$ by (13)–(14), the density formula
for $w'$ and bounded normal moments in (16), where $u_+=\max(u,0)$.
For (20), squaring (22) gives
$M^2\le C_K\exp((\beta+\beta')(2u_++u_+^2/d^2)+C_K|l|)$,
using $k^{-1}e^{\beta'd^2}\le C$. Thus the positive $u$ tail decays
exponentially since $\beta+\beta'<1$. The negative tail costs at
most $Ce^{C u_-}$ before the block cutoff
$\exp(-c e^{u_-/2})$. The bin sum converges by its Gaussian factor.
This proves uniform removal of the cutoffs, including the $z$ cutoff
by the observation after (18).

### Consequences for transfer errors

For nonnegative first-class tests tending to zero in probability on
$\mathcal B$ at every fixed $u$ and $v\to0$, we have
$\Lambda{\cal R}_\Lambda(B)=o(1)$ along **every** $k,\Lambda\to\infty$.
Indeed on bounded bins and compact rectangles in $u,z$ use (21) or
the first-class bounds and dominated convergence, then the cutoffs
above. This applies to (19) by (16) and to $|R_i-R_j|$ by (17).
For the constant test the result is $O(1)$. Since
\[
 E\sum_{j:0<v\le1}f_j B_{Ij}
                   \le\Lambda G_0J+{\cal R}_\Lambda(B),
\]
take $\Lambda=\varepsilon/\sqrt J$ for each fixed $\varepsilon>0$,
then let $\varepsilon\downarrow0$. This gives $o(\sqrt J)$ for the
vanishing tests and $O(\sqrt J)$ for the constant (take $\varepsilon=1$).
We may assume $J>0$, as (11) gives $f=C$ otherwise.

On far transfers the same tests, including the constant, cost
$o(\sqrt J)$ by Cauchy–Schwarz against $H$ and uniform integrability
of the squared maximum test divided by $H$. Here are details for
the possibly label-dependent factors in (19). With $u_i=d(X_i-d)$,
$k\Pr(u_i>t)\le C e^{-t}$ for all real $t$ by the scalar density
bound. Conditioning on $Z$ and taking a union bound shows
$\max_i e^{\beta u_i}|Y_i|$ has bounded moments of some order
greater than two for any choice of unit $Z$ functionals, by the tail bound
$C t^{-1/\beta} k^{-1}\sum_i E|Y_i|^{1/\beta}$ at level $t>0$. For $U$ use Hölder and the maximum
without a factor. Also $\max|X_i|/\sqrt k$ has bounded moments of
every fixed order. The shift costs at most $e^{\beta|\tau|}$.
For (14) use (13) and on the exceptional set the polynomial bound.
Together with the inverse slope moments this proves the required
uniform integrability. The far mass tends to zero, proving the claim.

In particular $e=O(\sqrt J)$ and (14) proves the second estimate of
(5). We also obtain, uniformly in $i$, for
$W_i'=w'(X_i)/(ds)$,
\[
 \left\|E[D_i W_i' Z]-\frac{\bar z}{ds}\right\|
             +|E[D_i W_i' U]|+
          E[|D_i| W_i' |X_i|/\sqrt k]=o(\sqrt J/k).                \tag{24}
\]
Indeed use (9) and the bounds on (19), summing both ends of each
transfer, choosing a maximizing unit vector separately for each norm.
Each of the resulting norms or absolute expectations is constant
across labels by equivariance. This is the replacement for the
single off-diagonal moment in Lu (22.3).

## The quadratic recovery and conclusion

For the first part of (5) restrict to a subsequence where $Q/(sJ)$
is bounded away from zero, since otherwise the upper bound is automatic
on a subsequence tending to zero. Use (20) with
$\psi_i=T_{\sqrt r}D_i/\sqrt Q$, of squared norm $1/k$ by
transitivity. Thus $H_i^*=T_rD_i/\sqrt Q$. In (23) set
$B_{ij}^0=E_i V_j(d)-E_j V_i(d)$. We claim
\[
             \mathbb E_{ij} E[(B_{ij}^0)_+^2]\le r^2+o(1),          \tag{25}
\]
where $\mathbb E_{ij}$ averages ordered distinct pairs.

The constant coefficients of $V_i(d)$ coincide. For any linear
coordinate $Y$ among $Z$ or $X_l$, $l\ne i$, regression gives
\[
 E[Y V_i(d)] =
 \frac{r\sqrt k}{N(d)\sqrt Q\,\phi(d)}
                   E[D_i \phi_\sigma(d-rX_i)Y].
\]
This follows by fixing $X_i=d$ at the smoothed endpoint, moving
the conditional density to the other endpoint and regressing $Y$
there. Since $w'(x)=r\phi_\sigma(d-rx)$, the multiplier of
$E[D_i W_i'Y]$ is $O(k/\sqrt J)$ by $N(d)\sim\sqrt{ks}/G_0$
and $\phi(d)\sim d/k$. Thus by (24) the linear parts on $Z$ agree
up to $o(1)$ in norm. The $X$ coefficient vector has zero $i$-th
entry and is constant on each of the two remaining stabilizer orbits.
Its projection on $\epsilon/\sqrt k$ is $o(1)$ by (24), subtracting
the missing $i$-th term from $U$. Its projection on $\mathbf1/\sqrt k$
is common by transitivity. Each of the two orbit coefficients is
$O(1/\sqrt k)$ by the unit norm bound. Filling in the missing entry
at that cost puts the vector in $\operatorname{span}(\mathbf1,\epsilon)$.
So all linear parts agree to $o(1)$.

The remaining parts have norms at most $c^2=r$ by smoothing, since
$\|F_i(d)\|_2\le1$. Their mean squared pairwise difference is at most
$2k r^2/(k-1)$ by expansion of the square, **without** a common
off-diagonal Gram entry. Applying $E_iE_j$ to the difference is
contractive. Reversal negates it, so half the mean square contributes
to (25). This proves the claim.

We finish the pair integral to record the constant. Along any
$\Lambda\to\infty$,
\[
                 \limsup \Lambda{\cal R}_\Lambda(B)
                                      \le G_0 r/2 .                \tag{26}
\]
For fixed $u\in\mathbb R$, $z>0$ put $v=z/\Lambda$. By (16), (17), (23) the integrand
after this substitution is bounded in mean, up to $o(1)$, by
\[
 e^{-(2-\beta)u}
       \mathbb E_{ij}E[1_{\mathcal B_0}(B_{ij}^0-\beta z)_+] .
\]
To see this first truncate the bins and exclude failure of the exceedance bounds, where
the estimates give bounded $p$ moments and the positive part is
Lipschitz. The slope error in the positive part is bounded by the
prescribed finite limiting slope times $z$ on $\mathcal B$.
Extending the nonnegative main term to all bins is harmless. The
discarded integral is uniformly small by (18). This argument applies
under integration on every compact rectangle by dominated convergence
of the positive excess over the main term.

Replace $1_{\mathcal B_0}$ by its limiting mean $\exp(-e^{-u})$.
Indeed its correlation with a copy at any fixed noise parameter in
$(0,1)$ tends to the square of this mean, by the same two-column
maximum computation as in (6). Hence every fixed positive Hermite
degree has vanishing norm. The other factor has bounded $L^2$ norm
and gradient energy uniformly in $i,j$ by the fixed smoothing in
$V_i(d)$ and Lipschitz truncation. Its squared tail above degree $m$
is $O(1/m)$ by Hermite expansion. This proves the replacement even
as the dimension varies. Now integrate the nonnegative main term
over the full strip $\mathbb R\times(0,\infty)$. The $u$ integral is
$\Gamma(2-\beta)=\alpha G_0$, the $z$ integral gives the squared
positive part divided by $2\beta$, and (25) gives (26), using (18)
to remove the cutoffs.

Finally $\sqrt Q=\langle D,H^*\rangle$. By (15) the far terms are
$o(\sqrt{sJ})$. The positive-part bound on the near terms gives
\[
 G_0\sqrt{Q/s}\le o(\sqrt J)+\Lambda G_0J+{\cal R}_\Lambda(B).
\]
Taking $\Lambda=\sqrt{r/(2J)}$ in (26) proves $Q\le(2r+o(1))sJ$.
This completes (5).

Since $E\langle D,h\rangle=-sJ$, the exact identity
$S(f)=S(C)-2sJ+2E\langle D,\widehat h-h\rangle+Q$
together with (3) and (5) yields
\[
 \frac{s-S(f)}s\ \ge\
 \left(\frac{\alpha^2r(1-r)}2-o(1)\right)(\lambda-\lambda_*)^2
                 +(2-2r-o(1))J,                                  \tag{27}
\]
absorbing the mixed error by twice the product bound. This holds along
every fitted sequence with ratio tending to one. Any sequence of
violations or nonstandard ties at unbounded even counts was shown to
have this ratio. Both coefficients are eventually positive, forcing
$\lambda=\lambda_*$ and $f=C$ almost surely. Then (1) embeds
$\mathbf1^\perp$ isometrically by extending $A$ with the unit vector
$\sqrt{k}b$ on $\epsilon/\sqrt k$. Conversely every such embedding
attains $s$. This proves TB2.

The loss in (27) controls the **variance** of the block contrast
relative to its simplex value. For example $H=E$ with the largest
within-block-centered score has $\lambda=0$ and relative deficit
asymptotic to $\alpha^2r(1-r)d^4/(2k^2)$ by (3). There is no
intertwining simplex in this input. Thus a uniform positive relative
gap when the embedding set is empty, as in Lu's Theorem 22.1, would
be false for this group.

## A uniform deficit and the voting consequence

For a fixed $r$ and sufficiently large even $k$, define
\[
 \Delta(f)=\min\left(1,\inf_{A,b}
         \{(1-E f_I)^2+(d^2|b|^2-d^2/k)^2\}\right)
\]
using (1), with empty infimum $+\infty$. Then for some $c_r>0$
independent of $k,H$,
\[
                         1-S(f)/s\ \ge\ c_r\Delta(f).              \tag{28}
\]
Otherwise there are unbounded counts and positive $\Delta$ with the
quotient having upper limit at most zero. As $\Delta\le1$ this gives
$\liminf S(f)/s\ge1$. Apply (27) and $e=O(\sqrt J)$ at the fitted
parameters for a contradiction. Zero $\Delta$ gives an embedded
simplex by compactness at each count. For fixed $k$ in this range
and varying $H$, vanishing relative deficit therefore implies vanishing
disagreement with an embedded simplex. Indeed use near-minimizers
in (28), then normalize $b$ to length $1/\sqrt k$. This changes all
scores by $o_P(1)$ and the normalized rule has the fixed iid gap law.

Now take uniform independent ballots $\omega_j\in[k]$, $1\le j\le N$,
retaining each independently with probability $r$ and otherwise
resampling for the second profile. Write $F_N$ for an equivariant
probability vector and use independent randomization at the two
profiles. Assume Lu (35.1), which requires for every fixed $D$ that
the maximum over
ballots of the sum of squared $L^2$ norms of the vector ANOVA components
containing that ballot and of degree at most $D$ tends to zero.
Vanishing maximal full component influence suffices at fixed $k$.
Lemma 35.3 of Lu gives Gaussian rules $g_N$ on $V^N$,
$V=\mathbf1^\perp$, retaining the candidate symmetry and individual
agreements up to $o(1)$ (the symmetry is exact). TB2 gives
\[
 \limsup_N S(F_N)\le s=\lim_N S(\mathrm{plurality}_{N,k}),
\]
where the last equality follows from the joint central limit theorem.

More precisely, convergence to $s$ holds exactly when $F_N$ agrees
with probability tending to one with the largest coordinate of
\[
 \sum_j B_j X_j,\quad X_j=\sqrt k\,P_V e_{\omega_j},\qquad
 B_j=v_jP_E+w_jP_{\mathbb R\epsilon},\quad
 \sum_j v_j^2=\sum_j w_j^2=1,\quad
 \max_j(|v_j|+|w_j|)\longrightarrow0 .                            \tag{29}
\]
The real weights may depend on $N$, and tie breaking is immaterial.
Indeed for necessity apply (28) to $g_N$. The nearby embedded simplex
has score map with blocks $B_j$ commuting with $G$ and
$\sum B_j B_j^\top=I_V$. Extend each block by zero on constants.
Ordered pairs also have just the two off-diagonal orbits, so every
block has the stated form. The law of the scores on Gaussian inputs is
standard on $V$. The first moment matrix of their winning vector on
$V$ is $\mu I_V$, $\mu=E\max_i G_i/(k-1)>0$ for $G$ standard on $V$,
by permutation invariance and trace. By regression the first-degree
blocks on the product space are $\mu B_j$. The Gaussian rule is
$o(1)$ away in $L^2$ from this winner, and by the construction of
Lemma 35.3 it is $o(1)$ away from a polynomial whose degree-one blocks
are $t_N E[F_N X_j^\top]$ with $t_N\to1$. Bessel's inequality and
(35.1) at degree one therefore imply $\max_j\|B_j\|_{\rm HS}\to0$.
Lu (35.5) now applies with the a.e. continuous winning-vector test,
transferring agreement to ballots. Conversely the joint triangular
array central limit theorem for (29) gives the two standard Gaussian
score vectors with cross-covariance $rI_V$ and null ties, proving
sufficiency. This proves TB3.

## Proof inputs and scope

The local argument uses the internal signed-interface and normal-flux
proofs linked above. The large-count proof is separate. It imports the
fixed-correlation fractional-cell estimates of Lu v1, (5.2), (5.4),
Theorems 9.1 and 10.3, (9.5), and Lemmas 16.1–16.2. TB3 uses Lemma 35.3 including its polynomial
construction and (35.5). Their statements
and the reductions in §§16 and 22 were checked against this application.
In particular no transitivity of pairs is assumed in those inputs.
The pair test and its normalization follow §§22.2–22.5. The new
estimates above handle the missing contrast, the two distinct
first-moment orbits and the displaced ties. This is an internal proof
using preprint results, without an independent verification of those
results, external review, or formal verification. No finite computation
or uniformity in $r$ is used.
