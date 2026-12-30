# Exceptional neighborhoods of transitive Gaussian winners

Use the notation and hypotheses of [TC](TRANSITIVE_COVARIANCE.md).
In particular $r\in(0,1)$ is fixed, $d=\bar\Phi^{-1}(1/k)$,
$\sigma^2=1-r^2$, $\alpha=1/(1+r)$, $\beta=1-\alpha$,
$G_0=\Gamma(\alpha)$, $s=s_k(r)$, and $T_i=t_i\cdot U$ are
unit Gaussian scores with covariance $R$ in the row-sum-one convention.
Write $c_{ij}=R_{ij}$ and $z_{ij}=d^2c_{ij}$ off the diagonal.
At a fixed cutoff $B\ge1$ put
\[
  \Gamma(i)=\{j\ne i:|z_{ij}|>B\},\qquad D=|\Gamma(i)|,\qquad
  L_i=[k]\setminus(\Gamma(i)\cup\{i\}),\qquad
  m^2=k^{-1}\sum_{j\in L_i}z_{ij}^2 .
\]
Transitivity makes both $D$ and $m$ independent of $i$. Call the
pairs in the graph exceptional and the other distinct pairs weak.

**EC.** There are $\varepsilon=\varepsilon(r,B)>0$ and $k_0(r,B)$
such that for $k\ge k_0$ the simplex bound with equality only for an
intertwining simplex holds for every equivariant Gaussian probability
vector with **some** fit (F) of TC satisfying $D\le k^\varepsilon$.
This covers arbitrary bounded degree, without restrictions on the
components, signs, multiplicities or proximity to singularity.
For equivariant linear winners one may test their own normalized
scores. In particular the fit test applies to nonlinear cyclic rules
with at most $k^\varepsilon$ exceptional lags.

Here $S(f)=\sum_i E[f_i(W) f_i(rW+\sigma W')]$ for independent
standard Gaussian inputs and $s$ is the agreement of the largest of
$k$ iid Gaussian coordinates. The fit maximizes $E\sum_i f_i w(T_i)$
with $w(x)=\bar\Phi((d-rx)/\sigma)$ over centered equivariant
directions of squared length $1-1/k$, adding the same independent
$N_0/\sqrt{k}$ to each score. The dummy makes each variance one.
As in TC the input action can be any finite dimensional orthogonal
representation. The conclusion is $S(f)\le s$, with equality forcing
$f$ to be an equivariant simplex winner almost surely.

This is a partial answer to [Lu v1, Question 40.4](https://arxiv.org/pdf/2612.31389).
Lu's Theorem 22.1 assumes transitivity on unordered pairs.
[Mulgund, Theorem 1.1](https://arxiv.org/pdf/2609.28452v2) compares
maxima of unit Gaussian families at each threshold. Adding the
independent common normal gives the comparison with iid scores in
our convention. It suggests the sign of the one-column term below.
We prove the required quantitative comparison directly.
[Dombry, Ribatet and Stoev, Theorems 1–2](https://arxiv.org/pdf/1503.05748v1)
pass from iid sample hitting partitions under a domain-of-attraction
hypothesis to a max-stable concurrence law and compute the latter.
Here rows can be dependent and the required scale is a vanishing
fraction of an already vanishing agreement probability. We use the
idea of counting a hit by a whole set, working at finite $k$.

## Reduction and scales

It suffices to exclude a sequence of violations or nonsimplex ties
with $k\to\infty$ and $1+D=k^{o(1)}$. Otherwise choose one at
$k\ge n$ with $D\le k^{1/n}$ for each $n$. TC handles $D=0$.
Its fit location argument through (C8) gives $S(f)/s\to1$,
$\eta^2=k^{-2}\sum_{i\ne j}z_{ij}^2\to0$, and
\[
 F(u)=\Pr(\max T_i\le x)\longrightarrow G(u)=\exp(-e^{-u}),
 \qquad x=d+u/d .
\]
For linear winners use TC through (C20) for the same conclusions
on their own scores. By Lu v1, Theorem 17.1 under (17.1), at each
fixed lower height the count of extremes has a Poisson limit,
and with high probability no exceptional pair is seen there, by
(17.4). The counts are uniformly integrable since their means converge
to the limiting mean. Hence for a draw from $f$ the probability of
missing the fitted maximum tends to zero by the limiting gap and (C8).

Pass to a subsequence on which $c_*=\max(0,\max_{i\ne j}c_{ij})$
has a limit. Write $h_c=\sqrt{(1-c)/(1+c)}$, $q_c=\bar\Phi(h_c d)$,
with limiting conventions at the endpoints. Coincident scores are
impossible eventually. Indeed by transitivity one coincidence
would make every high label incident to one. The dummy excludes
correlation $-1$. Given $T_i=x$, the chance of any positive exceptional
neighbor beating $i$ is
\[
 \delta(u)=\Pr\{\exists j\in\Gamma(i),\ c_{ij}>0:
      Z_j>h_{c_{ij}}x\},\qquad
 Z_j=(T_j-c_{ij}T_i)/\sqrt{1-c_{ij}^2}.
 \tag{E1}
\]
The residual vector is independent of $T_i$.
Integrating on $[u-1,u]$ against $\lambda(v)=k\phi(d+v/d)/d$
counts a subset of the high labels incident to exceptional pairs.
Monotonicity and uniform integrability show $\delta(u)\to0$.
In particular $d h_{c_*}\to\infty$.

Let $I$ be the winner, $C_i=1_{\{I=i\}}$ and
$C_i^*=1_{\{T_i\ge\max_{j\in L_i}T_j\}}$.
We prove $1-S(C)/s\gtrsim A$ with
\[
 A=\begin{cases}
 m^2+D/k+\displaystyle\sum_{j\in\Gamma(i):c_{ij}>0}q_{c_{ij}},
                                      &\lim c_*<1,\\
 m^2+\delta(0),                       &c_*\to1 .
 \end{cases}                                                     \tag{E2}
\]
In both cases $A=o(1)$ and $A\ge D/k$ eventually. In the second,
$\delta(0)\ge q_{c_*}=k^{-o(1)}$, so every fixed polynomial saving
is negligible. We also show that the nonlinear corrections cannot
recover this loss. Implicit constants can depend on the subsequential
limit in the first case.

## Conditional rectangles

Here and below $w$ in a rectangle estimate denotes the largest
negative part of the scaled upper thresholds. On $|x_a|\le Kd$,
$x_a=d+u_a/d$, bounds $C_N e^{-Nw}$ are available for **every**
fixed $N$, with constants allowed to depend on $K,N$. We explain
precisely the estimates used.

For one column, even after deleting $k^{o(1)}$ rows the Gumbel limit
holds by the union bound. The cdf in the scaled threshold is log-concave
by Prékopa's theorem. Bound its logarithm on the left by the secant
extension through $-H,0$ for large fixed $H$, whose limiting slope
is $(e^H-1)/H$. This gives the stated tails. It also works in the
first case of (E2) uniformly along $R_t=(1-t)I+tR$, $0\le t\le1$.
Indeed rectangle differentiation as in TC (C3) bounds the weak
interpolation cost on compacts by $O(m)$ and the exceptional cost by
$O(kD k^{-2/(1+c_*)+o(1)})=o(1)$, integrating each two-coordinate
density to a tail difference. Two or finitely many columns with
within-row covariance $\Sigma$ fixed positive definite, unit diagonal
and full covariance $R_t\otimes\Sigma$, have joint limit
$\prod_a G(u_a)$ at the applicable $t$ (only $t=1$ needed in the
second case). Interpolate the cross-column correlations from zero.
Weak pairs cost $O(m)$ and the remaining $O(k(1+D))$ pairs have
absolute cross correlation bounded away from one. The estimates are
uniform on compact families of such $\Sigma$.

Pin finitely many mutually weak rows at arbitrary values of magnitude
at most $Kd$, and delete their closed graph neighborhoods and up to
$k^{o(1)}$ further rows. Pins may involve just some of the columns.
On the remaining rows, conditional survival has the same limit and
tails. Couple to random pin values with residuals unchanged. Outside
random pin values larger than $K'd$, scaled shifts in each surviving
row $l$ are bounded by $C\sum_p|z_{lp}|$, summing over pin rows $p$.
The discarded probability can be made $O(k^{-M})$ for any fixed $M$
by increasing $K'$. Thus tails follow from a bounded shift and the
compact error is $O(m+k^{-1+o(1)})$ by marginal densities and deletions.
The argument also works for a fixed number of pins with uniformly
bounded inverse covariance whenever the retained rows are weak to all
pins. For joint convergence of two copies of a conditioned column with
a fixed transverse noise correlation, couple each copy to its own
random pin values with that same correlation between copies. This
restores the original two-column law. The same coupling works with
independent noise replicas given the input, using the joint input
and noise Gaussian array.

For mutually weak pin rows the survival difference from the original
unconditioned rectangle has the sharper bounds
\[
 o(m)+O(k^{-1+o(1)})\ \text{on compacts},\qquad
 C_N(m+k^{-1+o(1)})e^{-Nw}\ \text{on the box}.                    \tag{E3}
\]
To see this, interpolate linearly from random to prescribed pin
values at fixed conditional covariance. Each scaled threshold velocity
is a linear combination of $z_{lp}$ with bounded coefficients independent
of $l$. A boundary derivative in column $a$ is a scaled marginal
density times a remaining conditional probability. The density is
at most $C_K e^{w}/k$ and on compacts equals
$k^{-1}(e^{-u_a}+o(1)+O(\sum_p|z_{lp}|))$ by regression.
The remaining probability has the arbitrary exponential tail by
dropping the new closed neighborhood. On compacts it is
$\prod_b G(u_b)+o(1)$ uniformly. Indeed after this deletion the
coupling above applies. The other coordinates at $l$ have regression
coefficients strictly below one on the new pin. For retained
neighbors of $l$, conditioning on the old pins in addition to
that scalar changes each value by $O(1/d)$ under the coupling to
random old pins given the new one. All retained rows and $l$ are
weak to the old pins. In a different column an exceedance costs a
fixed negative power of $k$ per neighbor. In the same column the
joint chance still tends to zero after this shift, by the next
paragraph. Thus the leading derivative is common over rows. The
signed row sum over retained labels is $O(d^2 k^{o(1)})$ by row
sums one, and the density errors cost $o(m)+O(m^2)$ after summation.
For tails use the unsigned row average $m$ and the arbitrary decay.
Initial deletions cost $O(k^{-1+o(1)})e^{-Nw}$ by integrating one
deleted pin above its threshold, dropping its neighbors, and using
the same conditional tail on the remaining rows. In this argument and
subsequent rectangle differentiations one can add independent noise at
vanishing variance with unit variance renormalization, prove the bounds
first for nonsingular arrays and pass to the limit. The pin inverses
used here stay bounded, the retained marginal variances stay positive
and the limits of the rectangles are continuous. Equivalently take a
sufficiently small regularization along each sequence with the original
graph fixed.

### Shifting a competing cluster

For any standard Gaussian marginals $Z_j$ and $b_j\ge1$ put
$P(l)=\Pr(\exists j: Z_j>b_j-l/b_j)$. Then
\[
                          P(l)\le e^{2l}P(0)\quad(l\ge0).          \tag{E4}
\]
For nonsingular laws write $a_j=b_j-l/b_j$ and split the union
according to the largest $Z_j-a_j$. Given $Z_j=a_j+v$, the chance
that $j$ leads is nondecreasing in $v$, since the other regression
coefficients are at most one. If its value at zero is $p_j$, then
$P(l)\ge\sum_j p_j\bar\Phi(a_j)$ whereas
$P'(l)=\sum_j p_j\phi(a_j)/b_j\le2P(l)$ by the normal hazard bound.
Approximation gives the singular case. This proves the assertion
used in (E3), since for $c\ge0$ a shift $O(1/d)$ before standardizing
costs $O(1)/(dh_c)$ after standardizing. If $\lim c_*<1$ one may
just use the union bound, also along $R_t$. Negative neighbors at
positive extreme heights have total cost $k^{-1+o(1)}$ on compacts.

The same bounds give, in both cases of (E2), for each $\theta<1$
sufficiently close to one,
\[
 \sum_i E(C_i^*-C_i)+
 \Pr(\exists j\in\Gamma(I): d(T_I-T_j)\le1)
                              \ \le C_\theta A^\theta .           \tag{E5}
\]
Indeed given $T_i=x\ge d/2$, the chance of a neighbor above $x-1/d$
is $\le CA e^{C u_-}$ by (E4) with $b_j=dh_{c_{ij}}$ for positives.
For negatives use $\bar\Phi(x-1/d)$ per label. Both events in (E5)
also require far survival. Interpolate this bound with $C_N e^{-Nu_-}$
and integrate against $\lambda(u)\le Ce^{-u}$. For $x<d/2$ use
monotonicity of the far conditional survival in $x$ and its bound
at $d/2$ against total mass $k$. This proves (E5) without a factor
counting the multiplicity of a near tie.

## Winner loss when the largest positive correlation stays below one

Assume $c_*\to c_0<1$. Write $c_{ij}=R_{ij}$ for $i\ne j$,
$z_{ij}=d^2c_{ij}$ and $q_c=\bar\Phi(h_c d)$ where
$h_c^2=(1-c)/(1+c)$. Use $q_{-1}=0$. In a fixed row $p$ let
$N$ consist of its $D$ exceptional neighbors and $U$ its $n=k-1-D$
other competitors. Put
\[
 m^2=k^{-1}\sum_{j\in U}z_{pj}^2,\qquad
 A=m^2+D/k+\sum_{j\in N:\ c_{pj}>0}q_{c_{pj}}.
\]
We assume $1\le D=k^{o(1)}$, so $q_*:=q_{c_*}\le k^{-\epsilon}$
for some fixed $\epsilon>0$, $A\gtrsim_B q_*\ge1/k$ (if the maximum is weak use $q_*=O_B(1/k)$), and $A\to0$.
We prove $1-S(R)/s\gtrsim_{B,r} A$. No separation from $-1$ is needed.

Use the notation of [(2)–(3) in the paired comparison](PAIRED_SIMPLEX.md)
at thresholds $x_1=x=d+u/d$, $x_2=y=d+v/d$. In particular
$F=\Phi_r(x,y)$, $L_c=\Phi_r(h_c x,h_c y)$, $M_c$ is survival
of both rows at correlation $c$ in the two columns, and
$W_k=k\varphi_r(x,y)/(s d^2)$. The expansion we need is
\[
 \frac{S(R)}s-1=\sum_{j\ne p} H_k(c_{pj})+o(A),\qquad
 H_k(c)=\int W_k\left[
 (L_c-F)F^{k-2}+\frac{k-2}{2}(M_c-F^2)F^{k-3}\right]du\,dv.       \tag{L}
\]
Indeed $H_k'(0)=0$ exactly by the common-covariance derivative
argument following (3) there, or by differentiating agreement at identity
in all edges equally. For a single edge the two endpoint winners
give the first term after dividing the total effect
of one edge by $2/k$, and the other $k-2$ winners give the second. More precisely the equicorrelation derivative
vanishes, and by permutation symmetry it is $k-1$ times $H_k'(0)$
with this normalization. The paired proof of (1) applies directly to these
first-order terms, including its twice differentiated convergence
for bounded $z=d^2c$. Explicitly, on bounded $z$ the limit
in the sense of a vanishing difference is
$k H_k(c)=\alpha^2(e^{rz}-1-r(e^z-1))+o(1)$.
For $z\to-\infty$ the limit of $kH_k$ is $-\alpha^2(1-r)$.
For $z\to+\infty$ the ratio $H_k/q_c$ differs by $o(1)$ from
$-(1+c)\beta\Gamma(\alpha+h_c^2)/G_0$. These follow by integrating
the two displayed terms in (L) with exactly the same gamma weights
as the two leading terms of paired (2).
Thus $-H_k(c)\gtrsim z^2/k$ on $|z|\le B$,
using the exact derivative at zero. For $|z|>B$ it is at least a
constant times $1/k+1_{\{c>0\}}q_c$, by the same convergence on
compacts and the two unbounded regimes of (1). These statements
follow along arbitrary subsequences, also for odd $k$ since the
integrals here use only integer powers. This gives the claim from (L).

### Conventions for the errors

We work inside $|x|,|y|\le Kd$ with $w=\max(0,-u,-v)\le\lambda d^2$,
for $K$ sufficiently large and $\lambda>0$ sufficiently small.
Absolute heights above $Kd$ cost $o(1/k)$ by the Gaussian winner
density even with fixed polynomial factors in $k$. For larger $w$
use survival on $U$ conditional on the winning row, or $F^{k-O(D)}$
in the comparison, with the arbitrary exponential tail above.
Thus those omissions cost $o(1/k)$. The bound
$W_k\le C e^{-\alpha(u+v)}$ permits errors $o(A)$ on compacts
dominated by $C_L A\exp(-Lw+\beta(u_++v_+))$ for each fixed $L$,
since $\beta<\alpha$. We use the same convention at other scales.
Any additional fixed exponential in $w$ is absorbed by increasing $L$.

The survival bound $C_L e^{-Lw}$ after deleting the exceptional
neighbors of a fixed number of pinned rows still holds when their
pin covariance has uniformly bounded inverse. Indeed, for values
bounded by a fixed multiple of $d$, coupling their regression
residuals to those with random pins moves every remaining threshold
by at most $C/d$ on a set of random pins of probability at least
$1/2$. Integrate over those random pins. This also applies to scalar
pins only. When full rows are needed after scalar pins we truncate
their partners at a sufficiently large multiple of $d$, at any
prescribed inverse polynomial cost by Gaussian tails. Such errors
are taken small enough for all polynomial factors and the box of
integration, separately from the dominated errors.

### Weak edges

Write $P_t$ for survival on $U$ without conditioning at covariance
$I+t(R-I)$ in the rows. Interpolate $P_1-F^n$ by the rectangle
derivative in (C3). A weak edge $ij$ pins one scalar in each row,
say in columns $a,b$. Its signed density factor is
$c_{ij}\Sigma_{ab}\varphi_{tc_{ij}\Sigma_{ab}}(x_a,x_b)$,
where $\Sigma$ is the two-column correlation matrix. Its absolute
value is at most $C|z_{ij}|e^{2w}/k^2$ by Mills' bounds. The sum
of these bounds is $O(m e^{2w})$.

After excluding the two pinned rows and their exceptional neighbors
the weak-pin estimate replaces conditional survival by $P_t$ up to
$o(m)+O(k^{-1+o(1)})$ in the above convention. Condition on both
full rows to do this, retaining the probability that the partners
pass. Here are the details for putting the neighbors back, using
only the two scalar pins to bound a failure.

* A row adjacent to just one pin has, in either column, mean
  $\rho x_a+O_K(1/d)$, where $\rho$ is its correlation with that
  pin, and variance at most $1-\rho^2$. For the other pin exchange
  $a,b$. Its failure probability is at most
  $C_K q_*\exp(Cw+\beta(u_++v_+))$. For $\rho\le0$ use the marginal
  normal tail at the threshold lowered by $C_K/d$. For $\rho>0$
  compare to the tail at $h_\rho d$. A different column costs
  at most the extra exponent $\rho (d(x_a-d))_+/(1+\rho)$ by
  the normal density ratio and Mills' bounds, with $\rho\le r$.
  In the same column a positive height increment only helps.
  Taking the minimum with the surviving rectangle bound and using
  the $3/4$ power of the failure bound gives total error at most
  $k^{o(1)}m q_*^{3/4}=o(A)$ with the indicated domination.
* At most $kD^2$ ordered pairs share an exceptional neighbor.
  Their whole weak density cost $O(D^2/k)$ is $o(A)$ if $c_0>0$
  since then $k q_*$ grows as a positive power. If $c_0=0$ the
  conditional mean of a shared neighbor is at most $o(d)$, using
  positivity of the thresholds and near independence of the two
  pins. Failure then costs an additional $k^{-\epsilon'}$ even
  after retaining half the survival exponent.

Consequently the weak part of $P_t'$ is
$P_t\sum_{ij} (dM_{tc_{ij}}/dt)+o(A)$ over unordered weak edges of
$U$, with the partner probabilities included in the derivative.
Here and below errors at the derivative level may be integrated in $t$.
The sum without $P_t$ is $O(e^{Cw}(m^2+Dd^2/k))$ by Taylor expansion
in $z$ with second derivative bound $Ce^{Cw}/k^2$ as in paired (3).
Indeed each signed weak row sum is $O(Dd^2)$ by the row sums of $R$,
also after the deletions. The exceptional part integrated in absolute
value costs $O(A)$ with exponential tails, as proved below.
It follows first that $P_t-F^n=O(A+Dd^2/k)$ with these tails.
Hence in the weak derivative we may replace $P_t$ by $F^{n-2}$
at cost $o(A)$ since $(A+Dd^2/k)^2=o(A)$. The weak contribution is
therefore $F^{n-2}\sum_{ij}(M_{c_{ij}}-F^2)+o(A)$.

Next pin row $p$ at $(x,y)$ and let $P$ denote the resulting survival
on $U$. To compare with $P_1$, write the two-column rows as
$X_i=c_{pi}X_p+Z_i$, with all $Z_i$ independent of $X_p$ jointly.
In the residual rectangle vary the thresholds
$(x,y)-c_{pi}[(1-t)V+t(x,y)]$ from $t=0$ to $1$, with $V$ a fresh
copy of $X_p$, and average. Truncate $V$ as for the other pins.
A threshold derivative pins one scalar in row $i$ and costs at most
$C |z_{pi}|e^w/k$ before survival. We now have the weak pins $p,i$,
with exceptional neighbors of $p$ already excluded. The same
replacement applies using $P_1$, with only the single-parent error.
Replacing $P_1$ by $F^{n-1}$ costs $o(A)$ since
$m(A+Dd^2/k)=o(A)$. Integrating the marginal derivative with its
partner probability gives exactly
\[
                    P-P_1=F^{n-1}\sum_{i\in U}(L_{c_{pi}}-F)+o(A).
\]
These differentiations may first be made short of singular covariance
and passed to the endpoint by continuity of the rectangles with
atomless marginal boundaries. The estimates are uniform there.

### Exceptional edges and the joint competition event

For an exceptional edge in $U$ its rectangle derivative integrated
without survival is bounded in absolute value by the sum of the
four absolute two-entry tail differences in (C23). This is
$O(e^{Cw}(1/k+q_c 1_{\{c>0\}})/k)$ by paired (3) and its tail bounds.
Retain arbitrary survival decay by deleting the neighbors of the
pins. For $tc<-1/2$ instead use the integrated bound from the tail
at correlation $-r/2$ for the entire remaining segment. It costs
$k^{-2-\epsilon'}$ per edge for small enough $\lambda$, by the
normal sum bound, so may be discarded throughout.

If $c_0=0$, after either pattern of scalar pins the positive parts
of both regression weights on the pins for any other row are $o(1)$
or the weights are nonpositive. Indeed the inverse two-by-two
correlation matrix has nonnegative entries for negative correlation,
and for positive correlation it tends to identity. Thus the deleted
neighbors fail with probability $o(1)$ in total on compacts. If
$c_0>0$, edges with $c\le c_0-\delta$ contribute $o(A)$ for every
fixed small $\delta>0$ by the tail bound and $D=k^{o(1)}$.
Likewise we can omit $tc\le c_0-\delta$ on the remaining edges,
and all opposite-column integrals since $rc_0<c_0$.
With $\delta$ small the equal-column pins give each neighbor a mean
at most $2c_*x_a/(1+tc)$, bounded below the threshold by a fixed
multiple of $d$ on compacts. Thus again they fail with probability
$o(1)$ in total. The pin partners also pass with probability $1-o(1)$
for same-column pins, and for opposite-column pins at $c_0=0$ the
partner regression sum is $(r+tc)/(1+rtc)$, bounded away from one.

In all retained cases survival outside these neighborhoods tends
uniformly on compacts to $\exp(-e^{-u}-e^{-v})$. Couple as above
to random scalar pins. The sum of the absolute scaled shifts divided
by $k$ is $O_K(m)$, and each shifted marginal boundary density
in scaled units is $O_K(1/k)$. Unconditional survival tends to the
stated limit by the absolute derivative bounds $O(m+A)$ and the
independent limit. Thus restoring the partner probabilities exactly
and replacing remaining survival by $F^{n-2}$ costs $o(A)$ in total
by domination. This gives the same formula as for weak edges.

Finally the conditional probability of far survival and **some**
neighbor in $N$ beating the pinned winner is
\[
                        F^n\sum_{j\in N}(1-L_{c_{pj}})+o(A).
\]
Here each individual failure costs $O(e^{Cw}(1/k+1_{\{c>0\}}q_c))$.
Negative $c<-1/2$ can be discarded at polynomial gain over $1/k$
for small $\lambda$. For the others condition on a single violating
height and retain survival decay as above, truncating large heights.
If $c_0>0$ discard $c\le c_0-\delta$ as before. On compacts, given
a violation in column $a$ the height is $x_a+O_P(1/d)$, with probability
$1-k^{-\epsilon'}$ of being at most $x_a+\delta' d$ for any small
fixed $\delta'>0$. Given that height $x_a+g$ and the winner pins,
another row $l$ in the same column has mean
\[
 \frac{c_{pl}+c_{jl}}{1+c}x_a+
           \frac{c_{jl}-c_{pl}c}{1-c^2}g,\qquad c=c_{pj}.
\]
In the other column the additional regression on the violating
height after pinning $p$ has the factor $r$, so the leading coefficient
is a convex combination of the displayed one and $c_{pl}$.
They are all bounded away from one as above. The other column at
$j$ itself has leading coefficient $r+(1-r)c<1$.
Hence the probability of **any** further violation in the exceptional
neighborhoods is $o(1)$ conditionally, by choosing $\delta'$ small,
with no multiplicity factor on the overshoot tail. The remaining
rows have the same survival limit by coupling. This proves the
display, counting clusters through the joint event.

Subtract this probability from $P$ and subtract the independent
baseline $F^{k-1}$. The term $F^n-F^{k-1}$ supplies
$D(1-F)F^{k-2}$ up to $O(D^2/k^2)$ with survival decay.
In the other terms powers of $F$ can likewise be changed by $O(D)$
at cost $O((D/k)(m+A))=o(A)$ using the absolute bounds above.
Replacing the edge sum on $U$ by $(k-2)/2$ times the row sum costs
the same, since $O(D)$ rows were omitted and the absolute row sums of
$M_c-F^2$ are $O(e^{Cw}(m+A)/k)$. Integration against $W_k$ proves (L).

## Winner loss when correlations approach one

Suppose now $c_*\to1$. Use $F(u)$ again for the one-column maximum
cdf, $F_0(u)=\Phi(x)^k$, $p_0(u)=\Phi(x)^{k-1}$. Put
\[
 p(u)=E(C_i\mid T_i=x),\quad p^*(u)=E(C_i^*\mid T_i=x),\quad
 L(u)=p^*(u)-p(u),\qquad
 M_b=\frac1k\sum_{j\in L_i}(e^{b z_{ij}}-1-b z_{ij}).
\]
Here $M_b=O_b(m^2)$. The function $L$ counts a hit by the exceptional
set when all ordinary competitors lose. We need a lower bound for
this simultaneous event and an upper bound on the transverse
covariance left after conditioning on the two winner heights.

### The hit survives ordinary competition

For every fixed $N$ and $\theta<1$ close to one, on $|x|\le Kd$,
\[
 0\le L(u)\le C_{N,\theta}\delta(0)^\theta e^{-Nu_-}.
\]
This follows as in (E5), since $D/k=o(\delta(0))$. Moreover
$L(u)\ge\delta(0)/2$ on some fixed interval $[H,H+1]$ for all large
$k$. First $\delta(u)\sim\delta(0)$ there for any fixed $H>0$.
Discard $h_c>\xi$ for any fixed small $\xi>0$, at cost
$k^{-\xi^2+o(1)}$. On the rest apply (E4) backwards from
$b_j=h_c x$ with $l=2\xi^2(H+1)$ and then let $\xi\downarrow0$.

Given $T_i=x$, the ordinary labels at graph distance two have total
chance $k^{-1+o(1)}$ to beat $i$ there. For each remaining $l\in L_i$
pin $T_l$ between $x$ and $2d$. It is weak to every exceptional
neighbor of $i$. Relative to conditioning on $T_i$ alone, couple by
restoring the random value of $T_l$ while retaining residuals.
Except for random values above $3d$ in absolute value the change in
each neighbor is $O_B(1/d)$, so (E4) bounds the conditional chance of a
positive hit by $C_B\delta(0)+O(k^{-3})$, uniformly for fixed $H>0$
with $C_B$ independent of $H$. The omitted upper tail above $2d$
for the actual $T_l$ summed over $l$ costs $k^{-3+o(1)}$.
Since the sum of ordinary upper tails given $T_i=x$ is at most
$C_B e^{-H}$, the joint cost of a positive hit and an ordinary
exceedance is at most $C_B' e^{-H}\delta(0)+o(\delta(0))$.
Take $H$ large. This argument never separates the positive hit
into a sum over neighbors.

### Ordinary competitors and one-column recovery

Write $a=e^{-u}$. We claim
\[
 p^*(u)=F(u)-a F(u)M_1+E(u),\qquad
 E(u)=o(A)\ \text{on compacts},\quad
 |E(u)|\le C_N A e^{-Nu_-}                                      \tag{E6}
\]
on $d/2\le x\le Kd$. Interpolate the value at $i$ from random to
$x$ as in the weak part of (L), now in one column. The initial
deletion costs $k^{-1+o(1)}$ with arbitrary lower-tail decay.
The boundary at $j\in L_i$ has integrated absolute weight bounded
by $C |z_{ij}| e^{u_-}/k$ before remaining survival. After deleting
the closed neighborhood of $j$, (E3) permits replacement of that
survival by $F(u)$ at summed cost $o(m^2)+k^{-1+o(1)}$ on compacts
and $O(m^2+k^{-1+o(1)})$ with arbitrary decay. Reinstating the
neighbors costs, before weighting, at most
$C\delta(0)e^{Cu_-}+k^{-1+o(1)}e^{Cu_-}$ by (E4) and the coupling
in (E3). Interpolating with the survival bound as in (E5) gives
summed error $O(m\delta(0)^{3/4})=o(A)$ with arbitrary decay.
Thus the integrated marginal changes are
$F(u)\sum_{j\in L_i}(\Phi(h_{c_{ij}}x)-\Phi(x))$ up to these errors.
For $|z|\le B$ the function $k\bar\Phi(h_{z/d^2}x)$ tends to $a e^z$
through two derivatives on compacts, with derivatives bounded by
$C_K e^{u_-}$ on the box by the normal formula. Its exact linear
part costs $O(Dd^2/k)e^{u_-}$ in the average by the row sum.
This proves (E6).

To see why the hit has a definite price, use $F'=\lambda p$ by
transitivity and differentiation at the winning coordinate. Let
$W_k(u,v)=k\varphi_r(x,d+v/d)/(sd^2)$ as in (L), and put
\[
 K_k(u)=\int W_k(u,v)p_0(v)\,dv,\qquad
 H_k^*(u)=F(u)/\Phi(x)-p(u).
\]
The following identities are exact:
\[
 \begin{split}
 F(u)-F_0(u)&=\int_u^\infty \lambda(t)
              \frac{F_0(u)}{F_0(t)}H_k^*(t)\,dt,\\
 \int K_k(p_0-p)&=\int g_k(t)H_k^*(t)\,dt,\\
 g_k(t)&=K_k(t)-\lambda(t)\int_{-\infty}^t
         \frac{K_k(u)}{\Phi(d+u/d)}\frac{F_0(u)}{F_0(t)}\,du .
 \end{split}                                                     \tag{E7}
\]
The first follows by differentiating $F/F_0$. For the second,
$K_k/\lambda$ is the expectation of the increasing $p_0$ at the
scaled noisy height given the first height, divided by $s$.
It is increasing, so the subtracted term is between zero and
$K_k(t)$ by $F_0'=\lambda F_0/\Phi$. Thus the interchange is
absolutely integrable since $F\le\Phi$, $|H_k^*|\le1$ and
$\int K_k\le k/s$.

On compacts $K_k(u)\to e^{-\alpha u}/G_0$ and
\[
 g_k(u)\longrightarrow
 \frac{a^\alpha}{G_0}\left(1-a^{1-\alpha}e^a
                            \int_a^\infty t^{\alpha-1}e^{-t}dt\right)>0 .
\]
This follows by the density limit and $F_0/\Phi=p_0$, using
$W_k\le C e^{-\alpha(u+v)}$ and the iid survival tails.
The subtracted fraction is the mean of $(1+Z/a)^{-\beta}$ for
unit exponential $Z$. In particular the $L$ term contributes at
least $c\delta(0)$ by the fixed interval above. In (E7) we can use
$H_k^*=L+a F M_1+E'$ on $d/2\le x\le Kd$, where $E'$ satisfies
the error bounds in (E6) since $F(1/\Phi-1)$ is polynomially small
with arbitrary lower-tail decay. For $x>Kd$ use $K_k\le C e^{-\alpha u}$ from the iid tails.
For $x<d/2$ we bound both terms in $H_k^*$ uniformly.
The row sums imply $\max T_j\le x$ requires the independent common
standard normal to be at most $\sqrt{k}x$. For $x<-d$ the ratio
$\Phi(\sqrt{k}x)/\Phi(x)$ is superpolynomially small, while on
$[-d,d/2]$ the lower tail of $F$ beats every polynomial.
The bound $p(u)\le p^*(u)$ at $x=d/2$ suffices throughout the
lower interval by monotonicity. Hence the lower tail in (E7)
costs $o(A)$.

The limiting integral of $g_k aF$ is $\alpha(1-\alpha)/2$.
Indeed the first term integrates to $\alpha$, and after interchanging
the second integral in (E7) the inner integral in the limit is
$\int_u^\infty e^{-2t}dt=a^2/2$, giving $\alpha(1+\alpha)/2$.
This evaluation concerns the box, with integrable tails from (E6).
The quadratic term in $p-p_0$ against $W_k$ is $o(A)$.
In detail, on the box the first line of (E7) gives
$|F-F_0|\le C A^\theta$ by integration of $\lambda |H_k^*|$
and the upper tail bound, increasing $K$ for the omitted tail.
Thus $|p-p_0|\le C A^\theta$ there. Interpolate with arbitrary
lower-tail decay, keeping an exponent above $1/2$. Integrate
against $e^{-\alpha u}$, using monotonicity down to $x=-Kd$
and the original Gaussian density for either height outside the
absolute box. We have proved
\[
 1-\iint W_k(u,v)p(u)p(v)\,du\,dv
       \ge \alpha\beta M_1+c\delta(0)-o(A).                       \tag{E8}
\]

### Recovering the transverse covariance

Given $T_i=x$, the winner indicator is a function of the orthogonal
Gaussian coordinates. Denote it by $B_u$, and denote its ordinary
competitor version by $B_u^*$. Conditioning on two winner pins leaves
these transverse inputs at correlation $r$. For any fixed $0<b<1$,
write $\operatorname{Cov}_b$ for covariance at that correlation.
We claim, with $a'=e^{-v}$,
\[
 \operatorname{Cov}_b(B_u^*,B_v^*)=
       aa'G(u)G(v) M_b+o(A) .                                    \tag{E9}
\]
The error is uniform on compacts and bounded by $C_N A e^{-Nw}$
on $d/2\le x,y\le Kd$, $y=d+v/d$, $w=\max(u_-,v_-)$.

Interpolate the transverse correlation $\tau$ from zero to $b$.
For labels $l,n\in L_i$ the cross derivative has coefficient
$c_{ln}-c_{il}c_{in}$ (use $c_{ll}=1$), times the two boundary
density and remaining conditional survival. Equal labels or labels
at graph distance at most two cost a fixed negative power of $k$
in total on compacts. The count is $k^{1+o(1)}$, the cross
correlation has magnitude at most $b$ and the marginal scaled
shifts are bounded. The density bound on the box has an extra
$C e^{Cw}$ by bounding both heights from below, and the survival
has arbitrary decay by deleting the pin neighborhoods. Here one
can realize the interpolation as full columns with covariance
$R\otimes\left(\begin{smallmatrix}1&\tau\\\tau&1\end{smallmatrix}\right)$
conditioned on row $i$ at $(x,y)$, so all these pin inverses are
uniformly bounded.

On the remaining ordered pairs the absolute weights including density
sum to $O((m+m^2/d^2)e^{2w})$. By (E3) replace survival outside the
pin neighborhoods by the unconditioned two-column survival up to
$o(A)$ after weighting, with the indicated domination. Reinstating
the other bounds costs $o(A)$ as well. In fact each restored row is
weak to $i$ and exceptional to at most one other pin. For its own
column use the joint bound $C\delta(0)e^{Cw}+k^{-1+o(1)}e^{Cw}$
by coupling as in (E6). For the opposite column at compact heights
the mean is at most $bd+O(1/d)$. For the compact estimate
restrict both heights to
$[(1-\xi)d,(1+\xi)d]$ for sufficiently small fixed $\xi>0$
depending on $b$. There the opposite-column bound, including the
unpinned partners, is polynomially small. Outside this smaller box
there is a direct uniform bound on the density-weighted cost.
If one height exceeds $(1+\xi)d$, the two weak marginal densities
supply an extra $O(e^{-\xi d^2})$ after $k^2/d^2$ normalization,
up to $C e^{Cw}$, and for $w>\xi d^2$ use extra survival decay.
This proves the claimed error bounds, interpolating hit probabilities
with survival as in (E6).

Here is the signed density calculation for the terms left after the
replacement. Use variables $X=z_{il}$, $Y=z_{in}$, $Z=z_{ln}$.
After multiplying the derivative by $k^2$ its density factor including
the coefficient is
\[
 (Z-XY/d^2)D_k(X,Y,Z),\quad
 D_k=\frac{k^2}{d^2}\varphi_{\mathcal V}
           \left(x(1-X/d^2),y(1-Y/d^2)\right),
\quad
 \mathcal V=
 \begin{pmatrix}
 1-X^2/d^4 &\tau(Z-XY/d^2)/d^2\\
 \tau(Z-XY/d^2)/d^2 &1-Y^2/d^4
 \end{pmatrix},
\]
where $\varphi_{\mathcal V}$ is the centered normal density.
On bounded arguments $D_k$ tends through two derivatives to
$aa'\exp(X+Y+\tau Z)$ on compact heights. It and those derivatives
are $O_K(e^{2w})$ throughout the box by the inverse formula.
The term with $XY/d^2$ costs $O(m^2/d^2)$ apart from this bound.
To set $X,Y$ to zero in $Z D_k$, first remove the terms
$Z[D_k(X,0,0)-D_k(0,0,0)]$ and the counterpart with $Y$.
They sum to $k^{-1+o(1)}$ in the average by the signed weak row sums
and the small number of excluded indices. The remaining error is
bounded up to the density bound by the average of
$|XYZ|+Z^2(|X|+|Y|)$, at most $3m^3$ by row second moments and
Cauchy–Schwarz. Finally $Z D_k(0,0,0)$ cancels to $k^{-1+o(1)}$
in the same way. What remains on compacts is the average of
$aa' Z(e^{\tau Z}-1)$ up to $o(A)$ by derivative convergence.
Extending to all ordered weak pairs costs $k^{-1+o(1)}$.
Integrating in $\tau$ and using the joint limit for the common
survival proves (E9).

We may replace both starred indicators by the actual ones in (E9)
at integrated cost $o(A)$ against $W_k$. Indeed take $r<b'<1$.
By (E9) on the diagonal at $b'^2$,
$\|T_{b'}(B_v^*-p^*(v))\|_2\le C_N\sqrt A e^{-Nv_-}$.
Gaussian hypercontractivity at $r/b'$ gives the same bound for
$T_r$ in some $L^p$ with $p>2$. A covariance against one deletion
thus costs $C_N\sqrt A e^{-Nv_-} L(u)^{1-1/p}$. Against two
deletions the absolute covariance is bounded by
$2(L(u)L(v))^\alpha$ by hypercontractivity at $\sqrt r$.
Both integrate to $o(A)$ by taking $\theta$ sufficiently close
to one. Outside the box use the marginal tail of $p^*$ for low
heights and the Gaussian winner density for high ones. Thus the
transverse contribution at $r$ is $\alpha^2 M_r+o(A)$ by the
gamma integral. Combining with (E8),
\[
 1-S(C)/s\ \ge\ \alpha^2(rM_1-M_r)+c\delta(0)-o(A)
                   \ \gtrsim\ A .                                \tag{E10}
\]
Indeed $r(e^z-1)-(e^{rz}-1)$ dominates $c_{B,r}z^2$ on $[-B,B]$.
This completes the comparison for linear winners in both cases.

## The nonlinear comparison

Write $D_i=f_i-C_i$ (the unsubscripted $D$ remains the graph degree),
$Q=\|T_{\sqrt r}(f-C)\|_2^2$, $u_i=d(T_i-d)$, $u=u_I$ and
$v=d(T_I-T_j)$. Use the following scores to define
$g_{ij}=G_0(h_i-h_j)/s$ and $J=G_0^{-1}E\sum_{j\ne I} f_j g_{Ij}$.
The purpose of $C_i^*$ is to avoid differentiating any exceptional
tie. Its difference from $C_i$ has small smoothed norm by (E5).

### The price and a comparison without the exceptional neighbors

Write $Y=rT+\sigma N$ with independent $N\sim N(0,R)$. Given $T$, let
$p_i,P_i$ be the density and cdf of $Y_i$, and $M$ the cdf of $\max Y$.
Use
\[
 h_i=\int p_i(y) M(y)/P_i(y)\,dy,\qquad
 \widehat h_i=T_r C_i,\quad \widehat h_i^*=T_r C_i^*,\qquad
 R_i^*=(\widehat h_i^*-h_i)/(s\sqrt A).
\]
Here $C_i^*$ requires $i$ to beat only the labels
$L_i=[k]\setminus(\{i\}\cup\Gamma(i))$. The reverse hazard $p_i/P_i$
increases in the mean, so the $h_i$ preserve order. Use $g_{ij},J,u_i,u,v$
as in TC with this $h$. Set $x=T_i$ and $y=d+t/d$. In $h_i$ the factor
multiplying $p_i$ is survival of the other labels given $Y_i\le y$,
hence one averages over $U\sim N(rx,\sigma^2)$ truncated above at $y$.
The two actual scores condition on $Y_i=y$ in their density integrals.

Here $U$ is a scalar integration variable only in the score comparison.
Write $\mathcal B=\{\max_{l\ne i,j}T_l\le T_i\}$ under a pair pin.
In the estimates below work first with inputs pinned in $[-Kd,Kd]$,
either $i$ alone or $i,j$ with $j\in L_i$. Conditional norms precede
the further event $\mathcal B$ of TC. Uniformly for every finite $p$,
\[
 \|(h_i+\widehat h_i^*)/s\|_{p\mid{\rm pins}}\le C_{p,K}e^{\beta u_i}.
 \tag{R1}
\]
Indeed $p_i(y)/(ds)\le C e^{-\alpha t+\beta u_i}$. Keep $|y|,|U|\le K'd$
with a sufficiently large fixed $K'$. The discarded integrated cost is
$O(k^{-M_0})$ for any prescribed $M_0$, choosing the cutoff for $y$
first and then a larger one for $U$, by normal tails and Mills' bounds
for the truncation denominator. This convention also applies below.
For each fixed value of the conditioning scalar, average the surviving
probability over the free $T$ and drop the neighborhoods of the pins.
The lower-tail estimate for a column with weak pins gives
$C_H e^{-Ht_-}$ for arbitrary fixed $H$. This works for all finite
norms by boundedness and increasing $H$. Integration proves (R1).

Take $0<\zeta<1-r$. Let $b$ be the first integer $b\ge0$ for which
the sum of conditional marginal noisy tails at
$\max(d+b/d,rT_I+\zeta d)$ is at most $1/2$. As in TC we have
$\Pr(b>n)\le C_{q,K}e^{-qn/2}$ at integers $n\ge0$ for every fixed
positive integer $q$, also under the indicated pins. Indeed remove
the pins and their neighborhoods, costing $k^{o(1)}\bar\Phi(\zeta d/\sigma)=o(1)$.
On failure at $n$ one can successively choose $q$ ordered labels,
each time deleting its entire closed neighborhood for the same cost.
The sum of products on these tuples is at least $3^{-q}$. At $d+n/d$
their expected products have the independent upper bound of TC up to
a constant, since every selected covariance off the diagonal is
$O(d^{-2})$ and conditional means are $O_K(1/d)$.

Integrate on an interval of length $1/d$ above the defining height
for $b$. There $M\ge1/2$ and the ratio of reverse hazards for $j$
and $I$ is at most $e^{-c v}$ by the density ratio. Thus
$g_{Ij}\ge H_*\min(1,v)$ with $H_*=c\exp[-C(u_-+b)]$ when
$u_-\le d^2/2,\ b\le d^2$, by the leading density. Everywhere one can
use $c/(ks)$ instead, starting at $rT_I+\sigma(d+2/d)$. Use the better
applicable slope. Its inverse has bounded unconditional moments of
every fixed order by the maximum lower tail and the bounds on $b$.
For weak pins at graph distance greater than two and compact $u$,
$v\downarrow0$, (C11) holds. Indeed $M(d+t/d)\to\exp(-e^{-t})$ in
probability by the one- and two-replica maximum limits, locally
uniformly by monotonicity. The omitted $k^{o(1)}$ labels have means
at most $rd+O(1/d)$ in either replica since they neighbor at most
one pin. The reverse hazard difference divided by $vds$ tends to
$\beta G_0^{-2} e^{-\alpha t+\beta u}$ on compact intervals by the
scalar formula. Integrate there first and use nonnegativity as in EP1 (11).

### The weak conditional derivative

First replace $h_i$ by $h_i^L$ requiring only $L_i$ in the survival
given $Y_i\le y$. Write $c_l=R_{il}$, $a_l=z_{il}/\sqrt A$ on $L_i$.
Then $\sum a_l^2\le k$ and $|\sum a_l|/k\le Dd^2/(k\sqrt A)=o(1)$.
Compare conditional survival at $Y_i=U$ and $Y_i=y$ by integrating
its derivative at $w=U+\lambda(y-U)$, $0\le\lambda\le1$. After division
by $\sqrt A$ the integrand in $d\lambda$ is
\[
 -\frac{y-U}{d}\sum_{l\in L_i} a_l
           \frac{p_{l\mid w}(y)}d\,B_l .
 \tag{R2}
\]
Here $p_{l\mid w}$ has mean $rT_l+c_l(w-rx)$ and variance
$\sigma^2(1-c_l^2)$, and $B_l$ is survival on $L_i\setminus\{l\}$
given $T,Y_i=w,Y_l=y$. This follows by shifting the thresholds of
the residual noise by $-c_l\,dw$. The rectangle probability is Lipschitz
along the segment by bounded marginal densities. Two simultaneous
boundary hits have zero facet mass except possibly when two normalized
residual directions coincide up to sign. Equal directions would give
$1-R_{lm}=O(d^{-4})$, excluded by separation. Opposite directions
can have coinciding boundaries only on a line in $(y,w)$, null for the
integrated formula since the coefficient of $y$ is nonzero.

For $1/\beta<p<1+1/r^2$ the contribution
$(\widehat h_i^*-h_i^L)/(s\sqrt A)$ has conditional $L^p$ bound
$C_K e^{\beta u_i}$ on one pin. On two weak pins with $|v|\le1$ the
bound has an extra factor of bounded pair-average square for
$|u_i|\le\epsilon_0 d^2$ with small fixed $\epsilon_0>0$, and of
pair-average square $k^{o(1)}$ elsewhere. On compact heights the
pair average of squared conditional norms tends to zero. These
averages include the supremum over $|v|\le1$ inside each summand.

On fixed boxes, including $|T_l|\le K''d$ for all $l$ by marginal tails
and the polynomial bound in (R2), we have
$p_{l\mid w}(y)/d\le C P_l'$ for $P_l'=\phi_\sigma(y-rT_l)/d$.
Omit from the sum for now the labels at distance at most two from
a second input pin $j$. For any $p<q<1+1/r^2$,
\[
 \left\|\sum_{\rm remaining}|a_l|P_l'\right\|_{q\mid{\rm pins}}
 \le C e^{C t_-}.
\]
Expand the integer part of the power. For a fractional remainder
use subadditivity on the already used labels and all their neighbors,
retaining the fractional power of the unused distant sum. Group
indices by connected components of their exceptional graph. For a
component of total multiplicity $b$, bound the product of density
factors by the sum of their $b$-th powers by weighted AM–GM.
Conditioning just on one representative per component now allows
Jensen on any distant fractional sum, whose conditional first moment
is $O(e^{Ct_-})$ by weak correlations and $\sum|a_l|\le k$.
For representatives the joint density on the box is bounded by a
constant times independent normal densities. Each power costs
$C e^{Ct_-} k^{-b/(1+(b-1)r^2)}$ by completing the square as in (C13).
The summed coefficient products per component are bounded by
$C (1+D)^q k^{\max(1,b/2)}$ by weighted AM–GM on the coefficients
and counting along a spanning tree rooted at the chosen coefficient.
For singletons omit the degree factor. Every $b>1$ has a strict
power saving, absorbing $k^{o(1)}$. This proves the bound.

For the omitted terms use
$B_{ij}'=\sum_{l\in L_i:\,{\rm dist}(l,j)\le2}|a_l|$,
whose pair-average square is $k^{o(1)}$ by Cauchy–Schwarz and counting.
Their norm costs at most $C B_{ij}'$, improved to $C k^{-c}B_{ij}'$
when $|u_i|,|t|\le\epsilon_0 d^2$. Indeed each conditional $T_l$ has
mean at most $(1+\epsilon_0)d+O(1/d)$ and variance at most one, leaving
a fixed multiple of $d$ between $y$ and the mean of $rT_l$.
Retain arbitrary $e^{-Ht_-}$ decay in the first moment with $B_l$
included by the weak-pin tail estimate. The extra noisy pin has scaled
marginal density $O(e^{Ct_-}/k)$ given the original pins and $Y_i=w$
for the remaining terms, or $O(1)$ for omitted terms. Even in the latter
case its conditional variance is bounded below by $\sigma^2(1-c_l^2)$,
so after deleting the pin neighborhoods all regression shifts are
still $O_K(1/d)$. Interpolate with the $q$ bound, then integrate
against the scalar density. The omitted contribution costs
$C e^{\beta u_i}B_{ij}'$ with a further factor $k^{-c'}$ if
$|u_i|\le\epsilon_0 d^2$, by the integrated tails in $t$.

For compact improvement it remains to square the sum over remaining
terms in (R2) at bounded $t$, with two independent noise draws given
$T$. Pairs $l,m$ at distance at most two, including repetitions, have
total absolute coefficient at most $k^{1+o(1)}$. Their joint density
in scaled units is at most $k^{-2/(1+r^2)+o(1)}$ by the two-variable
density since the inter-replica correlation is at most $r^2+O(d^{-2})$.
Otherwise the density times survival equals
\[
 k^{-2}\left(e^{-2t-2e^{-t}}+o(1)+
 O_K(|z_{li}|+|z_{lj}|+|z_{mi}|+|z_{mj}|+|z_{lm}|)\right).
\]
Indeed the density estimate follows by the fixed-size inverse expansion
(C2) with the two conditioning scalars $w=O_K(d)$ fixed. Away from the
pin neighborhoods use the two-replica limit. Among the restored labels
in $L_i$, neighbors of $j$ or of the opposite noisy pin have mean at
most $(r+o(1))d$, hence negligible total tail. For the same-replica
neighbors of $l$ use the joint conditional cluster estimate given
$Y_l=y$. Additional pins are weak to each such restored label and
to $l$, so Gaussian regression changes their scores by at most
$O_K(1/d)$ on coupling back to random additional pins of size $O_K(d)$,
with negligible complement. The same holds for $m$.
The error averages to $o(1)$ against $|a_l a_m|$, by Cauchy–Schwarz
on the two uniform indices and the vanishing scaled mean square.
The constant cancels since $\sum a_l=o(k)$ and deleting
$k^{o(1)}$ indices costs $k^{1/2+o(1)}$ in absolute sum.
Interpolate this $L^2$ improvement with the $q$ bound and integrate
to obtain the asserted compact estimate.

### Deleting neighbors from the provisional score

We check the same bounds for $(h_i^L-h_i)/(s\sqrt A)$ for $x\ge0$.
Write $q_*=q_{c_*}$. First suppose
$c_*\le1-\delta_0$ for fixed $\delta_0>0$. For $l\in\Gamma(i)$ set
$c=R_{il}$, $h_c=\sqrt{(1-c)/(1+c)}$ and
$Z=(T_l-cx)/\sqrt{1-c^2}$. The conditional chance of $Y_l>y$ given
$Y_i=U$ is
\[
 F(U)=\bar\Phi\left(\frac{(y-cU)/\sqrt{1-c^2}-rZ}{\sigma}\right).
\]
For $c\ge0$ this is at most $F(y)$. For $c<0$ and $y\ge0$, replace
$U$ by the stochastically smaller standard normal conditioned to be
nonpositive as in EP1 (15), then release that restriction at cost two.
The resulting bounds are Gaussian smoothings of upper-tail indicators
with respective correlations $r,r\sqrt{1-c^2}$ and thresholds $h_c y,y$.
On a single pin $Z$ is standard. On weak double pins with $l$ weak
to $j$ it has variance at most one and mean
$O_K(1/(d\sqrt{1-c^2}))$, so the threshold shift after multiplying
by the corresponding correlation is $O_K(1/d)$. If $c_*\to0$, even
for $l$ neighboring $j$ the upward shift is $o(d)$, since
$R_{lj}\le c_*$ and $T_j=x+O(1/d)$ with $x\ge0$.
Thus for $y\ge0$ Gaussian hypercontractivity bounds the conditional
$L^q$ norm of the averaged crossing probability by
\[
 k^{o(1)} e^{C t_-}(q_*+1/k)^{1/(1+(q-1)r^2)}.
\]
Indeed the reduced variance only decreases the smoothing correlation
after standardization and increases a positive standardized threshold.
For $y<0$ the same bound follows by increasing $C$. Sum over $D$
labels, interpolate with arbitrary survival decay as in (R1), retaining
an exponent strictly above $1/2$, and integrate. Since $A\ge q_*+1/k$
up to constants and $q_*+1/k\le k^{-c'}$, the result after normalization
is $O(k^{-c''} e^{\beta u_i})$. If $c_*$ has a positive limit,
double pins with a shared neighbor can use (R1) directly. Their
fraction $k^{-1+o(1)}$ is $o(A)$ since $q_*\ge k^{-1+c'}$.

Finally suppose $c_*\to1$, so $A\ge k^{-o(1)}$. If
$0\le x\le(1+\epsilon_0)d$ and $y\ge(1-\epsilon_0)d$,
$P_i(y)\ge1/2$ and the averaged crossing is at most twice
$\Pr(Y_l>y\mid T)$. Except for shared neighbors this has every
fixed conditional norm $O(k^{-c})$ for some $c>0$ by the noisy
mean bound used after (R2). The remaining $y$ tail is negligible
by (R1)'s survival argument, and for $x>(1+\epsilon_0)d$ retain
the crude $k^{o(1)}$ loss after normalization. Shared neighbors are
again paid for by their fraction. These uses of (R1) apply also to
$h_i^L$ by exactly the same proof.

### Charging the conditional error

Here $\mathcal R_\Lambda(B)$ denotes the expected sum of
$(B_{Ij}-\Lambda g_{Ij})_+$ on weak transfers with $0<v\le1$,
without the factors $f_j$. On these pairs use (C18) for $|R_i^*|+|R_j^*|$, summing over
$b$ as in TC. For $|u|\le\epsilon_0 d^2/2$ the averaged squared
norm bound is $C e^{2\beta u}$ with compact improvement to $o(1)$.
The density bound $C_K e^{-2u-u^2/d^2}$ and arbitrary exponential
decay in $u_-$ from $\mathcal B$ give an integrable majorant.
The remaining heights absorb the $k^{o(1)}$ losses, using crude
polynomial bounds if either input is negative or outside the box,
with $K$ large. Thus $\Lambda\mathcal R_\Lambda=o(1)$ uniformly
for this test on weak pairs. Optimization gives total absolute
transfer cost $o(\sqrt J)$ for the normalized residual there.

For $v>1$ the maximum of $|R_i^*|$ over $T_i\ge0$ has bounded
moment of some order $p_0\in(2,1/\beta)$. Indeed integrate the
one-pin estimates against $Ce^{-u_i}du_i$ as after (C18), using
$p>1/\beta$ on negative scaled heights, $p_0$ on positive ones.
The loss $k^{o(1)}$ for $u_i>\epsilon_0 d^2$ is absorbed by the
strict exponent. Outside the box use marginal tails and polynomial
bounds. Likewise (R1) gives bounded $p_0$ moment for $\max h_i/s$,
so $J=o(1)$ by vanishing disagreement. Cauchy–Schwarz against $H_*$
and its inverse moments now give $o(\sqrt J)$ on far transfers for
nonnegative inputs. For negative inputs (R1) at arbitrarily high
orders shows that the maximum of $(h_i+\widehat h_i^*)/s$ there is
at most $k^{-\beta}$ except with probability $O(k^{-M_0})$ by a
union bound, enlarging $K$ as needed. Likewise $H_*\ge k^{-\beta/2}$
with the same exception allowance. This costs $o(J)+o(A)$ before
division by $\sqrt A$, since $A\ge1/k$.

For near transfers along exceptional edges, (E5) gives mass
$O(A^\theta)$. The same maximum bound and Hölder give total cost
$O(A^{\theta(1-1/p_0)})=o(\sqrt A)$ for the normalized residual
on nonnegative inputs, choosing $\theta$ sufficiently close to one.
Negative inputs in a near transfer force the maximum below $1/d$,
at superpolynomial cost. Thus
\[
 |E\langle f-C,\widehat h^*-h\rangle|/s=o(J+A).                   \tag{R3}
\]
To restore the true scores, use the [transitive small-set bound](TWO_BLOCK_SIMPLEX.md)
following the definitions of $c_k,\delta$ there. A nonnegative
equivariant vector bounded coordinatewise by one, of total expected
mass $b\le1$, has squared $T_{\sqrt r}$ norm at most
$kJ_r(b/k)\le Cs b^{2\alpha}$. Apply it to $C^*-C$ using (E5).
Since $2\alpha>1$,
\[
 \|T_{\sqrt r}(C^*-C)\|_2^2=o(s A),\qquad
 |E\langle f-C,\widehat h-\widehat h^*\rangle|
                                \le\sqrt Q\,o(\sqrt{s A}).        \tag{R4}
\]

### The transverse linear coefficient

It remains to prove
\[
                    Q/s\le 2r J+o(J+A).                          \tag{R5}
\]
We give the changes to the smoothed test argument (C14)–(C19) of TC.
Here $U$ again denotes the full input with the dummy coordinate,
$w$ the objective function of (F), and $\Pi_i=I-t_it_i^\top$.
For $C_i^*$ integration by parts as in (C19) gives
\[
 \Pi_i E[C_i^* w'(T_i)U]=-\frac{d^2s}{k^2}
                      \sum_{j\in L_i}L_{ij}^* \Pi_i t_j,
\]
where $L_{ij}^*$ uses the definition before (C19) with the remaining
constraints restricted to $L_i\setminus\{j\}$. Multiple active
facets have zero boundary mass. Indeed the two differences
from $t_i$ to two distinct competitors cannot be proportional since
a line meets the unit sphere in at most two points.

There is a common $L^0=O(1)$ such that
\[
 \left(\frac1k\sum_{j\ne i}
  |1_{\{j\in L_i\}} L_{ij}^*-L^0|^2\right)^{1/2}
                \le C(m+A^{3/4})+k^{-1/2+o(1)},                 \tag{R6}
\]
taking omitted coefficients as zero. Use the independent pair density
and the actual one-column unconditioned survival for $L^0$.
On a weak pair the relative density error on the box is
$O_K(|z_{ij}|)$. For the survival first delete the neighbors of $j$
and apply (E3). To restore them, the retained neighbors are weak
to $i$. Given $T_j=x$, coupling the extra pin $i$ to its random
value costs a shift $O_K(1/d)$, so (E4) and the negative-neighbor
bound give $CA e^{Cu_-}$ for $x\ge d/2$, plus an arbitrarily small
polynomial tail. Interpolate with survival to obtain the power
$3/4$ and arbitrary lower-tail decay. These errors integrate by
$w'(x)/(ds)\le C e^{\beta u}$ and the scaled weak pair density
bound $C_K e^{-2u}/k^2$. Below $d/2$ use survival alone, outside
$|x|\le Kd$ the Gaussian pair density, taking $K$ large.
This proves (R6).

The contribution of the differences in (R6) is $o(ds\sqrt A/k)$.
Indeed divide by $ds/k$ and bound it by the right side of (R6)
times $d\sqrt{\|R\|_{\rm op}/k}\le d/\sqrt k+\sqrt\eta$.
Use $\eta\le m+d^2\sqrt{D/k}$ and $A\ge m^2+1/k$.
For the last term of (R6), if $m\ge k^{-1/4}$ the term alone is
$o(\sqrt A)$, and otherwise the multiplier saves a fixed power.
The common coefficient gives the projection of a common vector.
Replacing $C_i^*$ by $C_i$ also costs $o(ds\sqrt A/k)$.
In any unit transverse direction the conditional moment given
$T_i=x$ is bounded in absolute value by $C_\nu L(u)^\nu$ for
any $\nu<1$ by Hölder, with $L(u)=E(C_i^*-C_i\mid T_i=x)$ in
both regimes. The proof of (E5) bounds this deletion probability
by $C_{N,\theta} A^\theta e^{-Nu_-}$ on the box. Integrate against
$\lambda(u) w'(x)/(ds)$ with $\nu\theta>1/2$, using Gaussian
tails outside. By stationarity of (F) as after (C19), the transverse
moments of $D_i$ are therefore projections of a single common vector
up to $o(ds\sqrt A/k)$.

### The smoothed test on weak ties

Discard the transfers $v>1$ and the near exceptional transfers from
the evaluation of the test. Their signed differences after $T_{\sqrt r}$
have norms $o(\sqrt{sJ})$ and $o(\sqrt{sA})$ respectively.
Indeed the first mass is $O_\xi(J^{1-\xi})$ for each $\xi>0$
by the inverse moments of $H_*$, the second is covered by (E5),
and the source and target vectors satisfy the small-set bound.
Here and below discard only from the pairing with the test. The test
itself still uses the entire $f-C$.

We may restrict to subsequences where $Q/s\gtrsim J+A$, since
otherwise a subsequence with ratio tending to zero already satisfies
(R5). Put $c=\sqrt r$, $\psi_i=T_c D_i/\sqrt Q$,
$H_i=T_c\psi_i$, $B_{ij}=G_0(H_j-H_i)/\sqrt s$ as in (C16).
The squared norms of $\psi_i$ are $1/k$. Use (C14) on $t_i^\perp$
over $j\in L_i$. In (C15) the diagonal and exceptional part of
the tensor Gram matrix now has normalized operator norm
$\le(1+D)/|L_i|$ by the absolute row sums, at every tensor power.
For the rest the projected unit vectors have off-diagonal entries
bounded by $C_B/d^2$ with root mean square $o(d^{-2})$ by the
projection formula in TC. Thus the same proof gives (C14) with
$k^{-1+o(1)}$ in place of $k^{-1}$ in the exponential term.
The strict slack $\gamma<1/2$, $\beta+\gamma<1$ absorbs this loss.

Consequently (C17) and its averaged $L^p$ error bound hold on
the weak pairs, with $B_{ij}^0=E_{ij}(V_j(d)-V_i(d))$ as there.
The regression identity in TC's conclusion and (R6) with the fit
give cancellation of the first Hermite parts to $o(1)$ after
$E_{ij}$, since the multiplier is $O(k/(ds\sqrt{J+A}))$.
The constants coincide and degrees at least two have norm at most
$r$ by transverse smoothing. By reversal and the sum over all pairs
as in TC, restricting a nonnegative sum to the weak pairs,
\[
               \operatorname{avg}_{\rm weak} E[(B_{ij}^0)_+^2]
                                                \le r^2+o(1).
\]
For explicitness, in the positive-excess integral (C18) use
$\mathcal R_\Lambda$ over weak pairs only. The averaged squared
norm bound on the box is
$C_K e^{\beta(x^2-d^2)}(1+k^{-1+o(1)}e^{\gamma x^2})$
including the variation of the second pin by the derivative
argument after (C18). The weak density bound, slope and
$C_N e^{-Nu_-}$ tail make the integral uniformly tight in $u$,
summing over $b$ with arbitrary exponential decay as in (R3).
Outside the box the individual bound from (C14) works unchanged.
On compact heights the averaged errors in (C17) cost $o(1)$ by
(C18), and the projected terms have bounded individual $L^p$
norms for some $p>2$. Thus the large $\Lambda v$ tail can be removed
as in TC, and the $k^{-1+o(1)}$ fraction of weak pairs at distance
two can be omitted from the projected terms.

At $v=l/\Lambda$ with fixed $l>0$, use (C11) on the other pairs.
The conditional indicator of $\mathcal B$ may be replaced in the
projected expectation by $G(u)$ as in TC. Indeed (E3)'s coupling gives
the one- and two-copy survival limits after the neighborhoods are
deleted, and (E4) restores them with $o(1)$ error since no neighbor
is shared. Thus every fixed positive Hermite degree of the indicator
has vanishing norm by the two-copy identity. The projected test
after positive-part truncation has bounded gradient energy, so its
high-degree tail is uniformly small. The summed density has limiting
factor $e^{-2u}$ in average absolute error by $m\to0$.
Integrating $(B_{ij}^0-\beta l)_+$ against
$e^{-(2-\beta)u}G(u)\,dl\,du$ as in TC now gives
\[
 \limsup_{k,\Lambda\to\infty}\Lambda\mathcal R_\Lambda(B)
 \le\Gamma(2-\beta)r^2/(2\beta)=G_0r/2 .
\]
Since $\sqrt Q=E\langle f-C,H\rangle$, the discarded norms and
the weak transfer estimate give
\[
 G_0\sqrt{Q/s}\le o(\sqrt{J+A})+\Lambda G_0J+\mathcal R_\Lambda(B).
\]
When $J=0$ we have $f=C$, and otherwise $\Lambda=\sqrt{r/(2J)}$
gives (R5).

Combining (L) or (E10) with (R3)–(R5) yields
\[
 1-S(f)/s=1-S(C)/s+2J-2E\langle f-C,\widehat h-h\rangle/s-Q/s
        \ge cA+(2-2r)J-o(A+J)>0 .
\]
This excludes the proposed sequence and proves EC.

## Consequences and the remaining gap

Fix $\gamma>0$. Suppose for each label all stabilizer orbits on
other labels of size below $\gamma k$ together contain at most
$k^{\varepsilon(r,1)}$ labels. Then every equivariant rule has the
comparison and rigidity for all sufficiently large $k$ depending only
on $r,\gamma$. Indeed on the larger orbits $|z_{ij}|\le\eta/\sqrt\gamma$
for any fit in a putative counterexample sequence. Thus EC applies
with $B=1$. For example take a transitive within-block action
independently in each equal block and a 2-transitive action on the
blocks, with block size at most $k^{\varepsilon(r,1)}$ and at least
two blocks. All labels outside the given block lie in one orbit.
For groups satisfying this orbit hypothesis Lu v1, Lemma 35.3 under
(35.1) gives the limiting plurality comparison at each sufficiently
large fixed $k$, just as in [TB3](TWO_BLOCK_SIMPLEX.md).

In particular a sequence of exceptions must eventually have more
than $k^{\varepsilon(r,B)}$ exceptional entries per row at **each
fixed** $B$, in every fit. Even without a degree hypothesis, the
entries very close to either endpoint cannot supply this many.
In fact uniformly for $1/2\le t\le1$,
\[
 \#\{j: |R_{ij}|\ge t\}\le
 C\exp\left((1-t^2)d^2/2+C d\sqrt{1-t^2}\right).                 \tag{E11}
\]
To prove this only use the maximum limit, transitivity and eventual
absence of ties. The function $p(u)=\Pr(I=j\mid T_j=x)$ is
nondecreasing by regression. For $-d^2/2\le u\le0$ it satisfies
$p(u)\int_u^{u+1}\lambda(v)dv\le F(u+1)$, giving arbitrary
exponential lower-tail decay by the unconditional secant bound.
Below this use monotonicity at $-d^2/2$. Thus
$\int\lambda\sqrt p=O(1)$. For every unit transverse linear
coordinate $Z$, Cauchy–Schwarz at fixed $T_j$ now gives
$E(|Z|\mid I=j)\le C$. Also
$E(T_j\mid I=j)=d+O(1/d)$ from the maximum tails.
For $R_{ij}\ge t$ it follows by projection that
$E(T_i\mid I=j)\ge td-C/d-C\sqrt{1-t^2}$, and for $R_{ij}\le-t$
use $-T_i$ instead. For either sign, if there are $n>0$ such
indices then their union of winner events has mass $n/k$.
The largest conditional mean of a standard normal at this mass
is its upper-tail mean, by rearrangement. Thus with
$z=\bar\Phi^{-1}(n/k)$,
$\phi(z)/\bar\Phi(z)\ge td-C/d-C\sqrt{1-t^2}$.
Mills' bounds first give $z\gtrsim d$, then
$z\ge td-O(1/d+\sqrt{1-t^2})$. Comparing tails at $z,d$ gives
(E11). In particular $t\to1$ gives at most $k^{o(1)}$ such labels.

More precisely, take $\varepsilon=\varepsilon(r,B)$ from EC,
reduced if necessary to be below one. Choose a **fixed** $t<1$
with $1-t^2<\varepsilon$. Then (E11) and $d^2\sim2\log k$ show
that eventually more than $k^\varepsilon/2$ labels per row must
lie in the band
\[
                        B/d^2<|R_{ij}|<t.
\]

One can also strengthen vanishing mean square to **every fixed
finite moment** on these sequences, without any graph assumption:
\[
      k^{-1}\sum_{j\ne i}|z_{ij}|^p\longrightarrow0
                             \qquad(0<p<\infty).                  \tag{E12}
\]
Here is a way to control the rare large values using the disjoint
winner events. For each fixed Hermite degree $n\ge1$ and symmetric
tensor $V$ of that order, let $P_V(U)$ be its normalized Hermite
polynomial as in TC (C15). Its squared norm is $\|V\|^2$ and
$E(P_V\mid T_j=x)=h_n(x)\langle V,t_j^{\otimes n}\rangle$,
where $h_n$ is the orthonormal probabilists' Hermite polynomial.
By monotonicity and $F'=\lambda p(u)$, $p(u)\to G(u)$ at fixed
heights, squeezing between averages on adjacent intervals and then
shrinking the intervals. Here $p(u)$ still denotes the conditional
winner probability. Choose fixed $H$ large depending on $n$, so
$3^n\sqrt{1-p(u)}<1/2$ for all $H\le u\le H+1$ eventually.
At each such pin the transverse polynomial has degree at most $n$.
Its fourth norm is at most $3^{n/2}$ times its second norm by Gaussian
hypercontractivity. Thus by Cauchy–Schwarz at least half the conditional
second moment remains on $\{I=j\}$. Bound the full conditional second
moment below by the squared conditional mean. Integrating over the
interval, where $|h_n(x)|\gtrsim_n d^n$, and summing disjointly gives
\[
 \frac1k\sum_j |\langle V,(dt_j)^{\otimes n}\rangle|^2
                         \le C_n\|V\|^2.
\]
By duality $\|k^{-1}\sum_j(dt_j)^{\otimes n}\|^2\le C_n$.
For even $n$ the left side is the mean of $|d^2 R_{ij}|^n$ over
all ordered pairs. Transitivity makes this a per-row bound. Interpolate
a higher even moment with the vanishing off-diagonal second moment
to obtain (E12), using Hölder directly below degree two.

The unrestricted case of Question 40.4 remains open here. The degree
hypothesis enters when removing distance-two neighborhoods, in the
moment count for (R2), and in the high tensor powers for the smoothed
test. A useful next target is a bound for those contributions with
cost measured by the probability of a hit among the moderately
correlated labels. Their number can be a power of $k$ even after
the near-endpoint estimate (E11). The one-column maximum comparison
alone does not control the transverse contribution (E9).

This is a written internal argument with the same imported preprint
inputs as TC. There is no numerical exponent or threshold, external
review or formal verification.
