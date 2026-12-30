# Nonlinear transfer for a transitive exceptional graph

This extends the nonlinear estimates of [EC](TRANSITIVE_CLUSTERS.md)
beyond the degree hypothesis. We adapt the surface and conditional
estimates of [the hierarchical comparison](HIERARCHICAL_SIMPLEX.md),
denoted by HT below. No block system is assumed. The deficit for
linear winners is a separate input.

## Statement

Fix $0<r<1$, and take a sequence of fitted equivariant probability
vectors as in [TC](TRANSITIVE_COVARIANCE.md), (F), with $k\to\infty$,
transitive label actions and $\liminf S(f)/s\ge1$. Use the notation
of TC and EC. In particular $T_i=t_i\cdot U$ are unit scores with
row sums one, $c_{ij}=t_i\cdot t_j$, $d=\bar\Phi^{-1}(1/k)$,
$z_{ij}=d^2c_{ij}$ off the diagonal, $C_i=1_{\{I=i\}}$ for the
winner $I$, and $s$ is the iid Gaussian winner agreement. Put
\[
 \Gamma(i)=\{j\ne i:|z_{ij}|>1\},\quad D=|\Gamma(i)|,\quad
 L_i=[k]\setminus(\Gamma(i)\cup\{i\}),\quad
 l^2=\frac1k\sum_{j\in L_i} z_{ij}^2 .
\]
Call pairs with $j\in L_i$ weak. Put
\[
 \delta=\Pr(\exists j\in\Gamma(i): c_{ij}>0,\ T_j>d\mid T_i=d),
 \qquad A=l^2+D/k+\delta .
\]

**Transfer.** There is $\xi_r>0$ with the following property.
Suppose $kA\ge k^{\epsilon_0}$ for some fixed $\epsilon_0>0$ and let
$P=o(1)$ be positive with
\[
                  P\gtrsim l^2+D/k+A^{1+\xi_r}.
                                                               \tag{T1}
\]
With $h_i,J,Q,C_i^*$ as in EC (R1)–(R5), one has
\[
 \begin{split}
 |E\langle f-C,T_r C^*-h\rangle|/s&=o(P+J),\\
 \|T_{\sqrt r}(C^*-C)\|_2^2/s&=o(P),\\
 Q/s&\le 2rJ+o(P+J).
 \end{split}                                                     \tag{T2}
\]
In particular
\[
 1-S(f)/s\ge 1-S(C)/s+(2-2r)J-o(P+J).                           \tag{T3}
\]
Thus a linear loss $\gtrsim P$ suffices. No upper comparison of $P$
with $A$ is required. This is an internal analytic implication,
with the same imported location and small-set inputs as TC.

Recall that $C_i^*$ requires $i$ to beat just $L_i$. Given $T$, let
$p_i,P_i$ be the conditional density and cdf of $Y_i$ in
$Y=rT+\sigma N$ with $\sigma^2=1-r^2$ and $N$ an independent score
column. Write $\mathcal M$ for the conditional cdf of $\max Y$.
Then for $\alpha=1/(1+r)$, $\beta=1-\alpha$, $G_0=\Gamma(\alpha)$,
\[
 h_i=\int p_i(y)\mathcal M(y)/P_i(y)\,dy,\quad
 g_{Ij}=G_0(h_I-h_j)/s,\quad J=E\sum_{j\ne I} f_j g_{Ij}/G_0,
 \quad Q=\|T_{\sqrt r}(f-C)\|_2^2 .
\]
Here $T_a$ denotes Gaussian smoothing at correlation $a$.
The reverse hazard orders the $h_i$ strictly by the heights.
In particular $J\ge0$.

For the choices of exponents below take $2<p_0<1/\beta$ and
$r<b_0<\sqrt r$. Choose
\[
  1/\beta<p<q'<1+1/b_0^2,\qquad
  1/2<h'<1/(1+(q'-1)b_0^2).
\]
Choose $\theta<1$ close to one and then $\xi_r>0$ small enough that
$\theta+\beta>1+\xi_r$ and
\[
       (1+\xi_r)/2<\min\{h',\theta(1-1/p_0),\alpha\theta,3/4\}.
                                                               \tag{T4}
\]
Thus $\sqrt P\gtrsim A^{(1+\xi_r)/2}$ and arbitrary inverse
polynomial errors can absorb the normalization by $\sqrt P$.

## Survival and pins

By TC through (C8), EC (E1), (E12) and their proofs before imposing a
degree bound, the scaled maximum is asymptotically standard Gumbel,
$\eta^2=k^{-1}\sum_{j\ne i}z_{ij}^2=o(1)$, every fixed positive
off-diagonal moment of $z$ tends to zero, $A\to0$, and
$d^2\min_{i\ne j}(1-c_{ij})\to\infty$. A draw from $f$ misses the
winner with probability $o(1)$. These statements use the marked
extreme process in [Lu v1, Theorem 17.1](https://arxiv.org/pdf/2612.31389)
under (17.1), in particular (17.4). Write
$x=d+u/d$, $y=d+v/d$, and $G(u)=\exp(-e^{-u})$.
Given $T_i=x\ge d/2$, the probability of some $\Gamma(i)$
competitor above $x-K/d$ is at most
\[
                       C_K A e^{C u_-}                         \tag{T5}
\]
for each fixed $K\ge0$, by EC (E4) for positives and the marginal
tail for negatives. For the latter the standardized threshold for a
negative edge is at least $x-K/d$ for large $k$.

We give details about two-column survival because counting pairs
at graph distance two need not give a small error. For any
fixed $0<a<1$, the two maxima at column correlation $a$ have joint
limit $G(u)G(v)$. To see this interpolate the column correlation
$\tau$ from zero to $a$ as in EC (E9), without pins. On compact
heights the weak pairs and all negative pairs cost $O(\eta)$,
since their two-boundary densities are at most $C d^2/k^2$.
The diagonal pairs cost $k^{1-2/(1+a)+o(1)}$. For the other pairs
fix the boundary $X_i=x$ in the first column and drop its remaining
constraints. Given this pin the second-column coordinate $Y_i=z$
has density $p_\tau(z)=\phi_{\sqrt{1-\tau^2}}(z-\tau x)$.
Given $z$, the second-column residuals after this coordinate are
independent of $X_i$. Keep the other positive exceptional neighbors
of $i$ in the second-column boundary integrals. Their sum with the
positive coefficients $c_{ij}$ is exactly the derivative of
\[
         H_i(z)=\Pr(\exists j\in\Gamma(i):c_{ij}>0,\quad
                                  Y_j>y\mid Y_i=z).
\]
This follows by translating each residual threshold by $-c_{ij}\,dz$.
Now $\int_0^a p_\tau(z)\,d\tau\le C_a/d$, by integration of
$C_a\exp(-(z-\tau x)^2/2)$, with an additional exponentially
small factor in $d^2$ for $z>y$. Since $H_i(y)=O(A)$ by (T5),
the sum after integration is $o(1)$ including the factor
$k\phi(x)=O(d)$. These rectangle computations also follow by
regularizing with independent Gaussian noise at fixed $k$, retaining
the fixed sets of indices and then passing to the limit. The pin
laws used for the bounds are continuous, with the remaining
one-dimensional boundaries atomless. This proves the joint limit.

Deleting the closed neighborhoods of any fixed number of rows does
not change these limits, by the union bound. Under finitely many
mutually weak row pins of magnitude at most $Kd$, in one or both
columns, the remaining rows after this deletion have the same limits.
Indeed coupling to random pins moves each remaining scaled height
by at most $C_K\sum_p|z_{jp}|$ at row $j$, summing over pin rows $p$,
except on an arbitrarily small inverse polynomial tail. This uses
bounded pin inverses and the fact that every retained row is weak to
all pins. Marginal densities give an $O_K(l)$ error on compacts,
apart from the omitted tail. The same proof works with correlated
transverse copies after the pins. As in EC, log concavity and the
secant bound on each unconditioned column, followed by bounded
shifts, give arbitrary lower-tail decay $C_{N,K}\exp(-Nw)$ on
absolute boxes of size $Kd$, where $w$ is the largest negative part
of the scaled thresholds. For this bound keep random pins of size
at most a sufficiently large multiple of $d$, of probability at
least $1/2$ independently of the residuals.

For later use the one-column survival difference from the undeleted,
unconditioned column after these pins is
$O_{N,K}((l+(D+1)/k)e^{-Nu_-})$.
For deletions, pin a deleted leaf above threshold and drop its
neighborhood for the remaining survival bound. For shifts, interpolate
the pin values as in EC (E3), now using unsigned velocities.
Each derivative costs at most $C_K e^{u_-}/k$ times the scaled
velocity and the remaining survival bound obtained by dropping the
new boundary's neighborhood. Sum using the row first absolute moment
on weak entries. The discarded Gaussian tails in these arguments can
be made smaller than any prescribed inverse power on the fixed box
by increasing the pin cutoffs.

### Restoring two neighborhoods in a noisy column

For the price we need the conditional noisy cdf itself to converge
in probability at compact heights given weak input pins $i,j$.
After deletion of both closed neighborhoods this follows uniformly
by the one- and two-copy limits just proved. In the two-copy argument
the noisy replicas have correlation $r^2$ and can be coupled to
random input pins by retaining the common input residuals.
Restoration holds in **pair average**, uniformly over bounded scaled
pin values. Here is a proof allowing shared neighbors.

Fix a compact scaled interval $K_0$ of positive length containing
the two pin values. The number of ordered weak pairs in $K_0$
is uniformly integrable. Indeed it converges by Lu (17.3)–(17.4)
to $N(N-1)$ for $N$ Poisson of mean $\mu=\int_{K_0} e^{-u}du$.
Its mean tends to $\mu^2$ by the weak density formula (C2) and
$l\to0$. On the other hand the chance that some input label in
$K_0$ has a noisy exceptional neighbor above $d-C/d$ tends to zero.
Condition on its height and on its noisy partner. The partner lies in
$[0,d-C/d]$ with probability $1-o(1)$, uniformly on $K_0$. On this
interval positive neighbors cost $O_C(A)$ by monotonicity and
(T5) at $d-C/d$, and negative ones cost $O_C(D/k)$. Sum against
the bounded expected high count. The partner itself has negligible
tail as well.

Multiplying the bad-event indicator by the weak pair count therefore
gives expectation $o(1)$. On a weak pair the scaled density is bounded
below by $c_{K_0}/k^2$ on the square. Moving the two pinned input
heights anywhere in this square by regression changes all noisy
heights by at most $C_{K_0}/d$ with the residuals fixed. Apply the
preceding estimate at a threshold lowered by this much. It bounds
the pair average of the supremum of the conditional restoration
probabilities by $o(1)$. This proves the required cdf convergence.
Monotonicity gives local uniformity in the noisy threshold. Thus
TC (C11) holds in pair-averaged probability on weak transfers as
$v=d(T_I-T_j)\downarrow0$, by the same nonnegative reverse hazard
integral as in EC (R1).

## Discards, price and the surface estimate

For the remainder $u=d(T_I-d)$ and $v=d(T_I-T_j)$ on a transfer.
By (T5) and the outside survival bound, EC (E5) holds with
$O(A^\theta)$. This also bounds the probability that any label
within $1/d$ of the maximum has a higher exceptional neighbor.
Indeed integrate at its height $x$, using (T5) and requiring
survival on its weak set at $x+1/d$. Combine the two bounds with
powers $\theta,1-\theta$ as in EC. Below $d/2$ use monotonicity of
this survival under the pin, and beyond $Kd$ the Gaussian tail.
Consequently on $0<v\le1$ we may keep just weak pairs for which the
target beats all of its own exceptional neighbors.

Choose $0<\zeta<1-r$, $y_0=\max(d,rT_I+\zeta d)$ and a sufficiently
large fixed integer $q$. Write
\[
  w_i(y)=\Pr(Y_i\ge y,\ i=\arg\max Y\mid T),\qquad
  W(y)=\sum_i w_i(y)=1-\mathcal M(y).
\]
Discard inputs where
$\sum_i\sum_{j\in\Gamma(i)}w_i(y_0)w_j(y_0)>c_q$
for a sufficiently small fixed $c_q>0$. Their probability is
$O_q(A)$ by [the noisy hit bound (H2)](TRANSITIVE_HITS.md).
Indeed two conditionally independent noisy replicas have correlation
$r^2$. Replace $y_0$ by $d$ for an upper bound and count the event
of some exceptional hit in the second replica once per high label
of the first.

In addition discard inputs where some label $i$ within $1/d$ of
the maximum has $\sum_{j\in\Gamma(i)}w_j(y_0)>1/(20q)$. This costs
$O_q(A^\theta)$. To verify the bound, condition on $T_i=x$ and
use $w_j(d)$ for the upper estimate. The conditional expectation
of the sum over exceptional neighbors is at most $C_r A$ for
$d/2\le x\le d$ by monotonicity on positive neighbors, (H2) of
the noisy hit bound at $x=d$ and marginal tails on negatives.
For $x>d$ its integral against $k\phi(x)\,dx$ is $O_r(A)$ directly
by that bound. On $[d/2,d]$ interpolate the Markov estimate with
outside survival at $x+1/d$ as for (E5), and below $d/2$ use
survival alone.

On retained inputs let $b$ be the first integer $b\ge0$ with
$W(\max(y_0,d+b/d))\le1/2$. Then unconditionally, and also given
two weak input pins of magnitude at most $Kd$ when requiring both
pinned labels within $1/d$ of the actual maximum on the left,
\[
       \Pr(\text{retained},\ b>n)\le C_{q,K} e^{-qn/2},
                            \qquad n=0,1,\ldots .                 \tag{T6}
\]
To see this take $y=\max(y_0,d+n/d)$ on failure. In $q$ independent
draws with probabilities $w_i(y)/W(y)$ the chance of any exceptional
pair is at most $4\binom q2 c_q$. Repetitions cost $o(1)$ since
$\max_i w_i(y_0)\le\bar\Phi(\zeta d/\sigma)$. Under the two pins the
chance of drawing from their closed neighborhoods is at most
$1/5+o(1)$ by the second discard. Thus the sum of products of
weights over ordered mutually weak tuples outside those neighborhoods
is bounded below by $2^{-q-1}$ for large $k$ and small enough $c_q$.
Bound the products above by products of conditional marginal noisy
tails at $d+n/d$. Their expectations cost $C_{q,K}k^{-q}e^{-qn/2}$
per tuple by TC following (C9). Indeed the noisy draws can use
independent noises. Their means given the pins are $O_K(1/d)$,
and their covariance is $I+O_q(d^{-2})$ by weak correlations.
Summing gives (T6).

By EC following (R1), the price slope
$g_{Ij}\ge H_*\min(1,v)$ uses $H_*=c\exp[-C(u_-+b)]$
for $u_-\le d^2/2$, $b\le d^2$, and the universal alternative
$c/(ks)$ everywhere. The proof only needs $\mathcal M\ge1/2$
at the defining height. The constants in the slope are independent
of $q$. On retained inputs $H_*^{-1}$ has any required fixed
finite moment by choosing $q$ sufficiently large.

For fixed $T_i=x$ restrict the slices $T_j=y$, $j\in L_i$,
$|x-y|\le1/d$, by requiring $j$ to beat $\Gamma(j)$ and all
labels in $L_i$ to be at most $y+1/d$. Both orientations of a
retained near transfer meet this restriction. The disjoint tube
estimate HT (H13) and its compact projection conclusion both hold
for these slices. Indeed shift each restricted slice by
$a v_j/d$, $3\le a\le4$, in the direction
$v_j=(t_j-c_{ij}t_i)/\sqrt{1-c_{ij}^2}$ in $t_i^\perp$.
Relative to any other label $m\in L_i$, the directional advantage
of $j$ is
\[
  \frac{1-c_{jm}-c_{ij}(c_{ij}-c_{im})}{\sqrt{1-c_{ij}^2}} .
\]
This is positive even on exceptional edges since
$|c_{ij}-c_{im}|\le\sqrt{2(1-c_{jm})}$ and
$\min_{j\ne m}d^2(1-c_{jm})\to\infty$. On weak edges it tends
uniformly to one. Hence $j$ becomes the unique leader in $L_i$,
as required for disjointness. The Gaussian density, Jensen and
hypercontractive estimates in HT (H13) now apply verbatim, including
the version with a transverse $L^p$ input and just one smoothing.
For compact projection the fixed tensor powers use EC (E12), since
projecting the weak-to-$i$ vectors changes any inner product by
$O(d^{-4})$. High degrees are negligible by factoring through a
slightly larger smoothing parameter as there.

## The error in the ordered score

Write
\[
       R_i^*=(T_r C_i^*-h_i)/(s\sqrt P),\qquad u_i=d(T_i-d).
\]
We prove HT (H14) at this normalization. At fixed $T_i=x$ with
$0\le x\le Kd$ one has on $t_i^\perp$
\[
 R_i^*=T_{r/b_0} F_i,\qquad \|F_i\|_p\le C_K e^{\beta u_i},
 \qquad \|F_i\|_p=o(1)\ \text{on compact scaled heights}.         \tag{T7}
\]
Also $(h_i+T_r C_i^*)/s$ has conditional norms of every finite
order bounded by $C e^{\beta u_i}$ on $|x|\le Kd$, by EC (R1)
with the survival estimates above.

Use transverse correlation $b_0$ in both scores while keeping the
scalar noisy law $N(rx,\sigma^2)$, as in HT (H14). The normalized
difference is $F_i$ by the semigroup identity. The integrand for
$h_i$ averages over that scalar truncated above at $y=d+t/d$.
First omit the exceptional neighbors from this average. Interpolate
the scalar from the truncated value $U_0$ to $y$, with current value
$w_0$. As in EC (R2) the derivative of the outside survival divided
by $\sqrt P$ is
\[
       -\frac{y-U_0}{d}\sum_{a\in L_i}\omega_a D_a,\qquad
       \omega_a=z_{ia}/\sqrt P .
\]
Here $D_a$ is the conditional boundary density divided by $d$,
with the other outside constraints imposed. The facet
differentiation is justified as in (R2), since the projected rows
are weak to $i$ and distinct directions satisfy the separation
above. We have
\[
   \frac1k\sum_a\omega_a^2=O(1),\qquad
   \frac1k\left|\sum_a\omega_a\right|
       \le\eta\sqrt{\frac{D}{kP}}=o(1)
\]
by (T1) and the signed row sum. Keep $|y|,|U_0|$ and the transverse
input projections on boxes of fixed multiples of $d$, choosing
successive cutoffs sufficiently large as in HT (H14). The tails
cost arbitrarily small inverse powers since the scaled conditional
densities are bounded and the normalizations polynomial.

For any subset $E\subset L_i$ the sum of $D_a$ over $E$ is bounded
on the box by a constant times the conditional probability of a
hit in $E$. Drop the other constraints and partition by largest
standardized margin as in EC (E4). The standardized hazards are
$O(d)$ and the standard deviations are bounded below. Before
smoothing by $T_{b_0}$ the event has measure at most
$C e^{t_-}|E|/k$ by weak marginal tails. Consequently
\[
 \left\|\sum_{a\in E}D_a\right\|_{q'}
     \le C\big(e^{t_-}|E|/k\big)^{1/(1+(q'-1)b_0^2)}
\]
up to the box errors. Integrate for $E=\{a:|\omega_a|>z\}$,
whose fraction is $O(\min(1,z^{-2}))$. As the exponent exceeds
$1/2$, this bounds the absolute weighted sum by $Ce^{Ct_-}$ in
$q'$-norm and makes large coefficient tails uniformly negligible
on compacts. Its first moment has arbitrary decay in $t_-$ by
pinning one boundary, deleting its neighborhood and using the
remaining survival. Interpolation gives this decay at $p$.

To prove compact improvement put $m_t=e^{-t}G(t)$. As in HT,
\[
 \begin{split}
 E D_a&=k^{-1}(m_t+o(1)+O(|z_{ia}|)),\\
 E D_aD_{a'}&\le k^{-2}
 (m_t^2+o(1)+O(|z_{ia}|+|z_{ia'}|+|z_{aa'}|))
                                     \qquad(a'\in L_a).
 \end{split}
\]
The scalar density gives the first estimate after restoring the
neighbors of $a$ in $L_i$. Given the boundary at $a$, coupling the
additional scalar at $i$ to a random one shifts those neighbors by
$O(1/d)$ outside negligible tails because they are weak to $i$.
Use (T5). The second estimate uses two independent transverse
noise draws given the input, with unconditional transverse correlation
$b_0^2$. Drop the closed neighborhoods of both boundary rows, use
the bivariate density and apply the two-column limit after pins.
No shared neighbor needs to be restored in this upper bound.

Here the same-block estimate of HT must be replaced. In the first
replica pin $a$ at $y$, costing $O(1/k)$ in scaled density, and
drop the first replica's other constraints. In the second replica
sum the boundary integrals over
$E_a=(\Gamma(a)\cup\{a\})\cap L_i$, retaining survival in this set.
The conditional marginal variances are bounded below by
$(1-b_0^4)(1-d^{-4})$ because the second transverse column contains
fresh independent noise. The means are $O(d)$. Thus the same
maximal-margin estimate bounds this scaled sum by $C$ times the
chance of a second-replica hit in $E_a$ given the first boundary.
This chance is $o(1)$ uniformly. Indeed regard the replicas as full
columns at correlation $b_0^2$ with both coordinates at row $i$
pinned at $w_0$. Coupling those pins to random values given the
first boundary at $a$ shifts the second heights on $E_a$ by
$O(1/d)$ except on a negligible tail. The regression coefficients
are $O(d^{-2})$ since $a$ and all retained rows are weak to $i$.
Now the partner at $a$ lies in $[0,y-C/d]$ with probability
$1-o(1)$ for any fixed $C$. Use monotonicity and (T5) for its
positive neighbors and the marginal bound for negative ones.
This proves
\[
             \sum_{a\in L_i}\sum_{a'\in E_a} E D_aD_{a'}=o(1).
\]
Since $E(\sum_a D_a)^2\ge(E\sum_a D_a)^2$, the weak-pair upper
estimates must saturate in total. More explicitly, the summed
positive parts of $E D_aD_{a'}-m_t^2/k^2$ tend to zero by the
bounds just proved and $l\to0$, and the signed sum has nonnegative
liminf. This gives convergence to zero in summed absolute value.
Thus $\sum_a\omega_a D_a\to0$ in second norm, first with bounded
coefficients up to their mean term, then using the uniform layer
tail and $k^{-1}\sum_{|\omega_a|>L}|\omega_a|\le C/L$.
Interpolation gives convergence at $p$.

For the exceptional neighbors omitted from the truncated average
use the union as in HT (H14). At $y\ge0$ positive neighbors are
bounded by setting the scalar to $y$ and applying (T5). For negative
neighbors replace the scalar by a standard normal conditioned to
be nonpositive, stochastically smaller when $x\ge0$, then remove
that conditioning at cost two. The resulting union before transverse
smoothing has mean at most $D\bar\Phi(y)$. The $q'$-norm of the
omission is at most
$Ce^{Ct_-} A^{1/(1+(q'-1)b_0^2)}$ before division by $\sqrt P$.
Below $d/2$ enlarge $C$ and use the trivial probability bound.
The omission also has arbitrary survival decay in all finite norms
by dropping exceptional neighbors, as in EC (R1). Interpolate,
retaining the power $h'$ of $A$, which is $o(\sqrt P)$ by (T4)
in the sense $A^{h'}=o(\sqrt P)$. Integrate both parts against
$p_i(y)/(ds)\le C e^{-\alpha t+\beta u_i}$ to obtain (T7).

## Completing the transfer

Here are details checking the scales in HT's application of TC
(C18) and EC (R3)–(R6). As in HT, the one-pin bounds give bounded
$p_0$-moments for $\max h_i/s$ and for $\max_{T_i\ge0}|R_i^*|$.
Integrate with exponent $p_0$ above $d$ and an exponent greater
than $1/\beta$ below $d$. In particular $J=o(1)$ by vanishing
disagreement. At negative input heights the maximum of
$(h_i+T_r C_i^*)/s$ there is at most $k^{-\beta}$ except with
arbitrarily small inverse polynomial probability by (R1) at high
orders. The retained slope is at least $k^{-\beta/2}$ with the
same prescribed exception allowance by (T6), taking $q$ large.

The discarded mass is $O(A^\theta)$. Its absolute pairing with
$T_r C^*-h$, divided by $s$, costs
$O(\sqrt P A^{\theta(1-1/p_0)})=o(P)$ for nonnegative heights.
Negative heights cost $O(k^{-\beta}A^\theta)+o(P)=o(P)$, using
$A\ge1/k$ and $\theta+\beta>1+\xi_r$. On retained far transfers
$v>1$ the mass is $O(J^{1-\epsilon})$ by inverse slope moments
for any sufficiently small fixed $\epsilon>0$. Take
$(1-\epsilon)(1-1/p_0)>1/2$ and $\alpha(1-\epsilon)>1/2$.
The corresponding costs are $o(\sqrt{PJ})$ for nonnegative
heights and $o(J)+o(P)$ for negative heights by the slope bound.
All restrictions are equivariant. Hence by the transitive small-set
estimate in EC (R4), the discarded and far signed transfers after
$T_{\sqrt r}$ have norm $o(\sqrt{s(P+J)})$ by (T4). The same
estimate on $C^*-C$ proves the second line of (T2).

On retained near transfers aggregate the scaled two-pin density
times the restricted conditional law over ordered weak pairs at
each $u,v$, without the $f_j$ weights. At fixed $b$ in (T6) the
mass on $|x|\le Kd$ is at most
\[
 C_{N,q,K} e^{-2u-u^2/d^2}\exp(-N u_- -qb/4)
\]
by taking the geometric mean of the outside survival and (T6)
after both pins. In particular the condition that both labels are
near the actual maximum in (T6) is met. Put $L=u+u^2/(2d^2)$.
On $x\ge1/d$ the $p$-norm to the $p$-th power on this measure
of $|R_I^*|+|R_j^*|$ is bounded by $C e^{-L+p\beta u}$ with
compact improvement to $o(1)$ by (T7) and the one-smoothing form
of the restricted surface estimate. For the test in TC (C16),
the corresponding bound is $C e^{-L+p_1\beta L}$ at some $p_1>2$
by scalar factorization and (H13). Both orientations use the same
estimate since the two heights differ by at most $1/d$.

Consequently the positive excess integrals of TC (C18), multiplied
by $\Lambda$, have exactly the domination in HT after (H14).
For clarity, at exponent $p_*>2$ use the squared norm times the
mass to power $1-2/p_*$ divided by the slope. This has decay
at least $e^{-(1-2\beta)L}$ for $u\ge0$ apart from the summable
$b$ factor. The negative tail and large $b$ are absorbed by the
mass exponent, taking $N,q$ sufficiently large. Use the universal
slope beyond $u_->d^2/2$ or $b>d^2$, the polynomial residual
bound for $x<1/d$, and the individual TC (C14) bound outside
the absolute box, as in HT. All required exponents are fixed
before choosing $q$. The compact improvement for the residual
therefore gives $o(\sqrt J)$ for its absolute transfer cost by
optimization as in EC (R3). Multiplying by $\sqrt P$ proves the
first line of (T2).

Finally, in EC (R6) the root mean square coefficient error for
$C_i^*$ is $O(\sqrt P)$. The omissions cost $O(\sqrt{D/k})$,
the weak density variation costs $O(l)$ and the one-column
survival estimate above costs $O(l+(D+1)/k)$. To restore the
second pin's neighbors keep only rows weak to $i$, as required by
$C_i^*$. Coupling the first pin away given the second shifts
these rows by $O(1/d)$, so (T5) and outside survival give
$O(A^{3/4})$ after integration as in (R6). The common coefficient
uses the actual unconditioned survival. Multiply the error by
$d\sqrt{\|R\|_{\rm op}/k}=o(1)$. Restoring $C_i$ in the moment
costs $o(ds\sqrt P/k)$ by (T5), survival and Hölder as after
(R6), retaining power $3/4$ of $A$. Thus the fit stationarity
conclusion there holds at scale $\sqrt P$.

On subsequences with $Q/s\gtrsim P+J$ take the TC (C16) test
with $\psi_i=T_{\sqrt r}(f_i-C_i)/\sqrt Q$. The preceding moment
estimate and TC's regression identity cancel the transverse linear
terms after projection to $o(1)$. The compact projection estimate
above and the scalar factorization give (C17) on retained pairs in
aggregated second norm. Constants agree and the remaining degrees
have second norm at most $r$. Reversal and the all-pairs squared
difference bound as in EC (R5) give
$k^{-2}\sum_{i,j:\,j\in L_i}E[(B_{ij}^0)_+^2]\le r^2+o(1)$.
At $v=a/\Lambda$ with fixed $a>0$, use (C11) in pair-averaged
probability on retained pairs. Its exceptional set costs $o(1)$
by the $p_1$ bound on compacts. For the resulting projected
positive part drop all restrictions except survival outside both
closed neighborhoods. Its indicator can be replaced by $G(u)$
as in TC's conclusion, by the one- and two-copy limits proved
above and bounded gradient energy of the projected positive part.
The scaled density tends to $e^{-2u}$ in pair average, including
the omission of $o(k)$ neighbors per row. The same integration
as HT after (H14), using $O(a^{1-p_1})$ for large $a$ on bounded
$u,b$, gives limsup of $\Lambda$ times the retained positive excess
at most $\Gamma(2-\beta)r^2/(2\beta)=G_0r/2$. Taking
$\Lambda=\sqrt{r/(2J)}$ gives the last line of (T2) by EC (R5).
At $J=0$ strict ordering gives $f=C$, and on subsequences with
$Q/s=o(P+J)$ the inequality already holds. Restoring $T_r C$
in the mixed term costs $o(\sqrt{PQ/s})$ after division by $s$,
by the second line of (T2). Expansion about $C$ proves (T3).
