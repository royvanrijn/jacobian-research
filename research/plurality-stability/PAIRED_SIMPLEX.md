# Gaussian noise stability with exchangeable pairs

Split $k=2n$ labels into $n$ pairs. Let $G=S_2\wr S_n$ permute the
pairs and independently swap the members of each pair. The input is a
standard Gaussian $W$ on an arbitrary finite dimensional real orthogonal
$G$-space $H$. A measurable probability vector $f(W)$ is equivariant if
$f(gW)=gf(W)$ almost surely for each $g$. Write $T_r$ for the
Ornstein–Uhlenbeck operator, $S(f)=\sum_i\langle f_i,T_r f_i\rangle$
and $s=s_k(r)$ for the stability of the largest of $k$ iid normal scores.

**EP1.** Fix $0<r<1$. For every sufficiently large even $k$, every such
equivariant rule satisfies $S(f)\le s$. Equality holds exactly
when $f$ selects the largest simplex coordinate from an equivariant
isometric embedding of $\mathbf1^\perp$, up to null sets.

This is a special case of [Lu, Question 40.4](https://arxiv.org/pdf/2612.31389).
The corresponding low-influence voting bound follows immediately from
Lu v1, Lemma 35.3 under (35.1), as in [TB3](TWO_BLOCK_SIMPLEX.md).
There is no uniformity as $r$ approaches either endpoint.

The proof fits a free correlation $t$ inside each pair. Even perfectly
anticorrelated scores are competitive to leading order. Their relative
loss is only of order $1/k$. The proof compares this loss with the
squared error in the conditional probabilities at a tie. A tie inside
one pair needs separate control because one label determines its partner
under the group action.

Use the notation of [the two-block proof](TWO_BLOCK_SIMPLEX.md),
\[
 d=\bar\Phi^{-1}(1/k),\quad \sigma=\sqrt{1-r^2},\quad
 \alpha=(1+r)^{-1},\quad\beta=r\alpha,\quad G_0=\Gamma(\alpha),
 \qquad s\sim e^{\beta d^2}G_0^2/(k\sigma).
\]
Here $\Phi,\bar\Phi,\phi$ are the standard normal cdf, upper tail and
density. Write $\phi_\sigma$ for the density with deviation $\sigma$,
$\varphi_a,\Phi_a$ for standard bivariate density and cdf with correlation
$a$, and $J_a(p)$ for the simultaneous upper tail at marginal mass $p$.
All limits are along even counts tending to infinity. Constants can
depend on $r$. A superpolynomial bound means $O_B(k^{-B})$ for each
fixed $B$.

## Exact paired family and the size of its loss

Let $T$ consist of independent standard normal pairs of correlation
$-1\le t<1$, $I=\arg\max T_i$, $C_i=1_{\{i=I\}}$ and
\[
 h=\sqrt{(1-t)/(1+t)},\qquad q=\bar\Phi(hd),\qquad z=d^2t .
\]
Use limits at $t=-1$. Whenever $d^2(1-t)\to\infty$ the following
asymptotics hold for $P_k(t)=S(C)/s$.
\[
\begin{array}{ll}
 k(P_k(t)-1)=\alpha^2[e^{rz}-1-r(e^z-1)]+o(1)
      & (z\ \text{bounded}),\\
 k(P_k(t)-1)\to-\alpha^2(1-r)& (z\to-\infty),\\
 (P_k(t)-1)/q=
 -(1+t)(1-\alpha)\Gamma(\alpha+h^2)/\Gamma(\alpha)+o(1)
       &(z\to+\infty).
\end{array}                                                       \tag{1}
\]
The first line holds through two derivatives in $z$ on compacts.
Its value and first derivative at zero are exact. In particular with
\[
 A=\min(1,z^2)(1/k+q)
\]
we have $1-P_k(t)\ge c A$ eventually along all these sequences, by
strict convexity of the exponential and Taylor's formula near zero.

To prove (1), put $x=d+u/d,\ y=d+v/d$. In a single row write
$(X,X')$ and $(Y,Y')$ for the two members' values in the two columns
at correlation $r$. Thus $(Y,Y')$ equals $t(X,X')$ plus an independent
copy scaled by $\sqrt{1-t^2}$. Put
\[
 M_t=\Pr(X,Y\le x,\ X',Y'\le y),\qquad
 L_t=\Phi_r(hx,hy),\qquad
 W_k=\frac{k\varphi_r(x,y)}{s d^2}.
\]
Conditioning on the winning label's two heights gives
\[
 P_k(t)=\int W_k L_t M_t^{n-1}\,du\,dv.                           \tag{2}
\]
At $t=-1$ take $L_t=1_{\{x,y>0\}}$ almost everywhere. We have
$W_k\le C e^{-\alpha(u+v)}$ with pointwise limit
$G_0^{-2} e^{-\alpha(u+v)}$. Put $a=e^{-u}, b=e^{-v}$. At $t=0$,
$M_0^{n-1}\to e^{-a-b}$ and $L_0\to1$. The limiting measure in
$(a,b)$ consists of two independent gamma laws with shape $\alpha$
and rate one.

Write $D_t$ for the probability that **each** row member has at least
one exceedance of its own column threshold. Then $M_t-M_0=D_t-D_0$.
For bounded $z$,
\[
 k^2 D_t\longrightarrow (a^2+b^2)e^z+2ab e^{rz},
 \qquad k(1-L_t)\longrightarrow(a+b)e^z,                         \tag{3}
\]
where the arrows mean a vanishing difference, also through two
derivatives. Indeed the four two-entry tails have correlations
$t,t,rt,rt$. Scaling both heights as above gives the product
exponential densities multiplied by $e^z$ or $e^{rz}$, including
the derivatives. Every triple tail costs $o(k^{-2})$ since two
entries from one member cost $k^{-2/(1+r)+o(1)}$ and the other
member $k^{-1+o(1)}$. More explicitly, on compact $z$ sets the
four-entry density and its first two $z$ derivatives are bounded by
\[
 C(1+\|\xi\|/d)^4 e^{C\|\xi\|^2/d^2}
         \varphi_r(\xi_1,\xi_2)\varphi_r(\xi_3,\xi_4)
\]
by differentiation, with coordinates grouped by member. The polynomial
can be absorbed into the exponential, inflating the two variances by
$1+O(d^{-2})$. This proves the triple estimate by bounding the sum
of two simultaneous entries, and gives integrable domination after
rescaling the two-entry tails (or apply the same bound to their
marginal densities). For $1-L_t$ rescale the two Gaussian variables
by $1/h$ and use the same density argument and Mills' ratio.
For $z\to-\infty$ both left sides in (3) tend to zero. At a common
positive threshold $m$ the two-entry tail with correlation $c$ is
at most $2\bar\Phi(m)\bar\Phi(h_c m)$, by splitting at the smaller
entry, where $h_c^2=(1-c)/(1+c)$. Apply this at
$m=\min(x,y)$ to $t$ and $rt$.

For $z\to+\infty$ take subsequences so that $t$ converges. Then
$hd\to\infty$, $kq\to\infty$, and
\[
 \frac{kD_t}{q}=(1+t)(a^{1+h^2}+b^{1+h^2})+o(1),\qquad
 \frac{1-L_t}{q}=a^{h^2}+b^{h^2}+o(1).
\]
Indeed the same-column joint tail above $x$ is exactly
$2\int_x^\infty\phi(w)\bar\Phi(hw)\,dw$ by splitting at the
smaller entry. At $w=d+l/d$ the tail ratio tends, up to $o(1)$,
to $e^{-h^2l}$ and is at most one for $l\ge0$. This gives the factor
$2/(1+h^2)=1+t$. Opposite-column pairs, which also bound intersections
between the two same-column events, are negligible since
$\bar\Phi(h_{rt}m)/q\to0$ by $(h_{rt}^2-h^2)d^2\ge c_r z$.
The double exceedance in $1-L_t$ is negligible by the Gaussian
sum bound.

All expansions integrate after differencing (2) against $t=0$.
For $m\ge0$ the scaled quantities in (3), including the derivatives
for $z$ bounded, or their analogues divided by $q$ above,
are bounded by $C\exp(C(u_-+v_-))$, with $u_-=\max(-u,0)$.
Use the inflated marginal tail bounds just proved when $z$ is
bounded, the two-entry inequality for negative $t$, and
$\bar\Phi(hm)/q\le C\exp(C(u_-+v_-))$ for $0\le h\le1$ by the
normal hazard bound. Also
\[
 \max(M_t,M_0)^{n-3}
 \le C\exp[-c(e^{u_-/2}+e^{v_-/2})]
\]
by the single-entry bounds and Mills' inequality. These estimates
dominate the scaled difference using the difference of powers, and
its derivatives by the product rule. For $m<0$ the power is exponentially
small in $k$, and the remaining factors integrated against $W_k$ cost
at most a polynomial. At fixed $u,v$ the first-order contribution
inside the limiting gamma expectation is
\[
 L_t-L_0+(k/2)(D_t-D_0).
\]
Indeed higher powers of $k(D_t-D_0)$ are negligible at the indicated
scales, likewise after differentiation on bounded $z$ sets. The
first line of (1) follows using
$Ea=\alpha$, $Ea^2=\alpha(\alpha+1)$, $Eab=\alpha^2$, and the
second by dropping the positive exponentials in that line. For the
third, the coefficient is
$[(1+t)(\alpha+h^2)-2]Ea^{h^2}$. The exact first derivative at zero
vanishes by permutation symmetry. At the identity covariance the
derivative is a linear form on symmetric matrices, by the density
formula. All off-diagonal entries have equal coefficients, and
perturbing them together preserves all decisions in law (common
noise and rescaling). This proves (1).

We also need the regime $d^2(1-t)\to B\in(0,\infty)$. Put
$b_0=\sqrt{B/2}$. The same single-column integral gives
$k\Pr(X,Y>x)\to 2a\bar\Phi(b_0)$, while every opposite-column
pair has simultaneous exceedance probability $o(1/k)$ by its
correlation being at most $r$. Thus
$M_t^{n-1}\to\exp[-\Phi(b_0)(a+b)]$, and (2) gives
\[
               P_k(t)\to \Phi_r(b_0,b_0)/\Phi(b_0)^{2\alpha}<1.    \tag{4}
\]
The weak inequality is Gaussian hypercontractivity
$\|T_{\sqrt r}1_{(-\infty,b_0]}\|_2\le
\|1_{(-\infty,b_0]}\|_{1+r}$. For strictness, equality would
maximize $\langle g,T_rg\rangle/\|g\|_{1+r}^2$ at that indicator.
Adding a small positive multiple of its complement increases the
numerator to first order and leaves the denominator stationary.

## Locating and fitting a paired rule

Take any sequence with $\liminf S(f)/s\ge1$. By Lu's reduction
through (22.4), which uses only transitivity as detailed through
[(7) of the two-block proof](TWO_BLOCK_SIMPLEX.md), $S(f)/s\to1$,
and there are equivariant unit directions $u_i$ whose projected
power scores $(k\bar\Phi(\langle u_i,W\rangle))^{-\beta}$ have
maximum expectation tending to $G_0$. The noisy scores in that
reduction have vanishing expected regret against a draw from $f$
and their threshold sets approximate the projected ones in summed
measure at each fixed positive level.

Let $E$ be the space of within-row differences and $F$ the centered
space of row constants in $\mathbb R^k$. An equivariant Gram matrix
has three entries (diagonal, partner, other), so is scalar on each
of $E,F,\mathbb R\mathbf1$. With $P_E,P_F$ the projections, take
any equivariant maps $U:E\to H,\ V:F\to H$ to the input satisfying
$U^*U=2a^2 I_E,\ V^*V=2b^2 I_F$, $a^2+b^2=1$, $a,b\ge0$. Their
ranges are orthogonal by the same Gram argument. On adjoining an
independent standard normal $N$ we obtain exactly paired scores
\[
 T_i=\langle U P_E e_i+ V P_F e_i,W\rangle+bN/\sqrt n,\qquad
 t=b^2-a^2.                                                       \tag{5}
\]
Indeed the Gram matrix on the enlarged space is scalar $2a^2$ on
$E$ and $2b^2$ on the whole row-constant space.

By dividing the nonconstant directions by a common scale, we can
write $\langle u_i,W\rangle=\ell(T_i-\bar T)+c L$, where
$\bar T$ is the mean of all scores, $L$ an independent invariant
normal (immaterial if $c=0$), and
$\ell^2(1-b^2/n)+c^2=1$. The case of constant directions is
excluded eventually by the maximum expectation. In fact $dc\to0$
and $d^2(1-t)\to\infty$. To see this, pass to limits of $dc,hd$
in $[0,\infty]$. The maximum of $T$, centered at $d$ and multiplied
by $d$, has limiting cdf $\exp[-\Phi(\lim hd)e^{-u}]$ by the same
two-entry integral as in (4), also at both endpoints. Here ties
inside a row at $t=1$ are allowed. Also $d\bar T=o_P(1)$. For
$dc\to\infty$ the scaled maximum of the original projections tends
to $-\infty$ since $d^2(1-\ell)\gg dc$. For $dc\to C<\infty$ the
limiting expected maximum power score is
\[
 G_0\Phi(\lim hd)^\beta \exp[-\beta(1-\beta)C^2/2].
\]
This follows by conditioning on $L$, with uniform integrability in
both cases by the union tail bound $v^{-1/\beta}$. The required
limit forces the two claims.

Consequently the uniform discrepancy between projections and (5)
is $o_P(1/d)$, using $\max |T_i|=O_P(d)$. The largest two scaled
scores have a strictly positive limiting gap. Indeed at each fixed
scaled level the probability of both row members exceeding is
$o(1/k)$, and counts in disjoint bounded intervals and the upper tail
converge to independent Poisson variables of intensities
$\int e^{-u}du$ by the multinomial limit on independent rows.
The same separation holds for the top power scores. Using the
threshold approximation on a finite fine grid covering the two with
arbitrarily high probability as in Lu's Lemma 22.2 gives
$e=E(1-f_I)\to0$.

Now minimize
\[
 E\big[w(T_I)-\sum_i f_iw(T_i)\big],\qquad
                  w(x)=\bar\Phi((d-rx)/\sigma),                   \tag{6}
\]
over (5) with $d^2(1-t)\ge1$. The parameter set is compact and
nonempty eventually. The previous choice gives $o(s)$ since
$w(d+u/d)/s\to e^{\beta u}/(\alpha G_0^2)$ locally uniformly,
$w(d+u/d)/s\le Ce^{\beta u}$ everywhere by integrating its density
bound, and $k\Pr(d(T_i-d)>u)\le Ce^{-u}$ gives uniform integrability
of the maximum. All minimizers satisfy $e\to0$. Indeed the scaled
maximum is tight by the union bound and one independent member per
row. On any compact interval the expected number of pairs of scores
there within scaled separation $\varepsilon$ is $O(\varepsilon)$
for members of distinct rows by independence. Within a row, given
the first score in that interval, the conditional density of the
other in scaled coordinates is bounded for $t\ge0$ by the constraint.
For $-1<t<0$ it is also bounded there by
$C\exp[-c d^2/(1-t^2)]/(d\sqrt{1-t^2})$, and for $t=-1$ both
cannot be in the interval. This proves separation in probability
and hence the claim about (6).

Write $D=f-C$ and $Q=\|T_{\sqrt r}D\|_2^2$. The small-set estimate
of [the two-block proof](TWO_BLOCK_SIMPLEX.md) gives
$Q\le Cs e^{1+(1-2\beta)}=o(s)$ by transitivity, so $P_k(t)\to1$
by the triangle inequality. By (4), $d^2(1-t)\to\infty$ at every
minimizer. We henceforth use a minimizing choice. The constraint
is inactive.

## Conditional probabilities and positive cost

The true conditional probability $\widehat h_i=T_r C_i$ uses
noisy scores $Y_i=rT_i+\sigma T_i'$ with $T'$ an independent copy
of $T$. Conditional on $T$, write $p_i(y),P_i(y)$ for the density
and cdf of $Y_i$, and $M_l(y)$ for the cdf of the maximum in row
$l$. Define provisional scores and residuals by
\[
 h_i=\int \frac{p_i(y)}{P_i(y)}\prod_l M_l(y)\,dy,\qquad
 R_i=(\widehat h_i-h_i)/s .
\]
These $h_i$ preserve the order of $T_i$ by strict monotonicity of
the normal reverse hazard in the mean. They are at most one since
$M_{l(i)}\le P_i$, where $l(i)$ denotes the row of $i$.
Put $u_i=d(T_i-d), u=u_I, v=d(T_I-T_j)$ and
\[
 g_{Ij}=G_0(h_I-h_j)/s,\qquad J=G_0^{-1} E\sum_{j\ne I} f_j g_{Ij}.
\]
We will show
\[
 Q\le(2r+o(1))sJ,\qquad
 |E\langle D,R\rangle|\le o(J)+o(\sqrt{AJ}).                      \tag{7}
\]

Use the exceedance bounds preceding (10) of
[the two-block proof](TWO_BLOCK_SIMPLEX.md), now on the $T_i$,
allowing deletion and arbitrary reinsertion of two whole rows.
Specifically at most $4+\sqrt{\log k}$ entries exceed $(1+\eta)d$,
the sum of conditional tails at $d$ on the lower entries is at
most a fixed constant, and even deleting eight entries the sum at
$d-L/d$ is at least $c e^{L/2}$ at all integers
$0\le L\le\eta_1d^2$ for suitably small constants $\eta,\eta_1>0$.
These hold outside a superpolynomial event. The proof there applies
on independent rows. The truncated summands per row are at
most twice the maximum single summand $O(k^{-c})$, giving the same
Bernstein estimate, and for the count use a binomial bound on rows
containing an exceptional entry with half the count cutoff.

On this good event, for $y=d+l/d$,
\[
 \prod_{a\ne l(i)} M_a(y)\le
 C\exp[-c\exp(\min(l_-,\eta_1 d^2)/2)].
\]
Indeed each row exceedance is at least half the sum of its two tails.
We also have
\[
 p_i(y)/(ds)\le C e^{-\alpha l+\beta u_i},\qquad
 (h_i+\widehat h_i)/s\le C e^{\beta u_i}+O(\exp(-k^c)).            \tag{8}
\]
For the latter bound integrate using the former for $l\ge-\eta_1d^2$
and the original density below. On this event and $u\ge-d^2/2$,
\[
 g_{Ij}\ge c e^{-Cu_-}\min(1,v).
                                                                    \tag{9}
\]
For the proof integrate on an interval of length $1/d$ starting at
$\max(d,rT_I+\zeta d)$ with $0<\zeta<1-r$. The full product is
bounded below by the upper exceedance estimate and the union bound
within each row. Each tail there is $O(k^{-c})$, including the few
high entries. The standardized distance above the leading mean lies
between $c d$ and $((1-r)d+r u_-/d+1/d)/\sigma$. The ratio of the
reverse hazard for $j$ to that for $I$ is at most $e^{-c v}$ by the
density ratio and $P_I\le P_j$. Integrating the leading density
gives (9) by the displayed distance bound. Everywhere, using instead
the interval starting at $rT_I+\sigma(d+2/d)$ gives (9) with slope
$c/(ks)$ by the union bound. Denote the applicable slope by $H$.
Then $H^{-1}$ has bounded moments of all fixed orders since
$\Pr(u<-l)\le\Phi(d-l/d)^n\le\exp(-c e^{l/2})$ for $0\le l\le d^2$.
Equation (8) and $e\to0$ give $J\to0$. As in (15) of the two-block
proof, the signed transfer $D_F$ from $I$ to those $j$ with $v>1$
satisfies
\[
                    \|T_{\sqrt r}D_F\|_2^2=o(sJ).                \tag{10}
\]
Indeed its mass is $O_\xi(J^{1-\xi})$ for any fixed $\xi>0$
by Hölder, and the same small-set bound applies. If $J=0$ then
$D=0$, so we may assume $J>0$.

For different rows pin $T_i=d+u/d,\ T_j=d+(u-v)/d$ with $u$ fixed
and $v\to0$ positive. On $\mathcal B=\{\max_{a\ne i,j} T_a\le T_i\}$
we have
\[
                      g_{ij}/v\ge\beta e^{\beta u}-o_P(1).        \tag{11}
\]
At fixed noisy height $d+l/d$, the product $\prod M_a$ converges
in probability to $\exp(-e^{-l})$. For unpinned rows the sum of
conditional single tails has that limiting intensity $e^{-l}$ by
its expectation and variance bounded by
$C k J_{r^2}(\bar\Phi(d+l/d))=o(1)$. Their maximum is negligible
by the same bound. The sum of within-row double tails tends to
zero in mean by $hd\to\infty$. The two pinned rows contribute
negligibly since the pinned scores are $d+O(1/d)$, and each partner
is $t$ times that plus a bounded-variance centered normal. The
product convergence holds locally uniformly by a monotone grid.
The reverse hazard difference divided by $vds$ tends locally
uniformly to $\beta G_0^{-2} e^{-\alpha l+\beta u}$ by differentiating
the scalar normal formula in the scaled score. Integrate first on
compact intervals and use $\int e^{-\alpha l-e^{-l}}dl=G_0$
and nonnegativity to obtain (11).

## The partner error

Set $\rho=1/k+q$, $b_*=\min(1,|z|)$ so $A=b_*^2\rho$.
Given $T_i=x$ write $T_{\mathrm{partner}}=tx+\sqrt{1-t^2}Z$,
where $Z$ is independent standard normal. For $t=-1$ take limits.
The integrand of $s R_i$ is $p_i(y)\prod_{a\ne l(i)} M_a(y)$
times a signed difference of partner probabilities. Its absolute
factor is
\[
 B_i(y)=\left|F(y)-E[F(U)]\right|,\qquad
 F(w)=\bar\Phi\left(\frac{(y-tw)/\sqrt{1-t^2}-rZ}{\sigma}\right), \tag{12}
\]
where $U$ is $N(rx,\sigma^2)$ conditioned to be at most $y$,
averaged independently of $Z$. Indeed the first term conditions
on the winning height, and the second on staying below it. At
$t=-1$ use $F(w)=1_{\{-w>y\}}$ away from null boundaries.
For $|z|\le1$ the mean value theorem gives
$B_i(y)\le C |t|(1+|x|+|y|)$ by the truncated normal formula.
Consequently everywhere
\[
 |R_i|\le C b_* k^C(1+|x|).                                      \tag{13}
\]

There exist $p>2$ and $\theta>1/2$, depending only on $r$, such
that for $x\ge0$ on the good event
\[
 |R_i|\le {\cal E}(x,Z),\qquad
 \|{\cal E}(x,Z)\|_{L^p(Z)}
       \le C b_* \rho^\theta
          \big(e^{\beta d(x-d)}+\exp(-k^c)(1+|x|)\big).            \tag{14}
\]
The envelope uses no row other than $i$'s. To verify this, use
the product bound before (8) under the integral. The part
$l<-\eta_1d^2$ satisfies the second bound by (13)'s argument.
For the rest $y=d+l/d>0$. We claim for some $\nu>0$
\[
 E_Z B_i(y)^p\le C b_*^p \rho^{1+\nu} e^{C l_-}.                  \tag{15}
\]
For $t\ge0$, $B_i(y)\le F(y)$ by monotonicity and
$E_Z F(y)^2=J_{r^2}(\bar\Phi(hy))$. For $t<0$,
$B_i(y)\le E F(U)$. The truncated $U$ stochastically dominates
a standard normal conditioned to be nonpositive. Indeed the
truncated law increases with the original mean and with the upper
cutoff, and decreasing the deviation at zero mean and cutoff also
increases it. Replacing $U$ by this smaller variable, then releasing
the nonpositivity restrictions in the two copies, gives
\[
 E_Z B_i(y)^2\le4 J_{(1-t^2)r^2}(\bar\Phi(y)).
\]
This includes $t=-1$. Bounding the standardized sum and using
Mills' ratio gives (15) for $|z|\ge1$, taking any
$1+\nu<2/(1+r^2)$. In the positive case use $h\le1$ and
$(hy)^2\ge(hd)^2-2l_-$.

For $|z|\le1$, the mean value theorem in (12) supplies $C|t|(y-U)$
times the supremum of the standard normal density at intermediate
arguments. When $U\ge-4(d+y)$ those arguments are at least
$[(1-C/d^2)y-C/d-rZ]/\sigma$. For $U<-4(d+y)$ use the trivial density
bound and stochastic domination as above. Thus
\[
 B_i(y)\le C |t|(1+y+d)
 \left[\exp\!\left(-\frac{((1-C/d^2)y-C/d-rZ)_+^2}{2\sigma^2}\right)
                 + e^{-7(d+y)^2}\right].
\]
The $Z$ expectation of the square of the first exponential is
bounded by $C\exp[-((1-C/d^2)y-C/d)_+^2/(1+r^2)]$ by completing
the square and the Gaussian upper tail bound. This proves (15)
also in this range, absorbing polynomial factors by decreasing
$\nu$ if needed. Choose $2<p<2(1+\nu)$, set
$\theta=(1+\nu)/p$ and integrate by Minkowski and (8) to obtain
(14), decreasing $c$ in the superpolynomial remainder.

We will also need (12) when both partners are pinned. For
$x=d+u/d$, $T_{\mathrm{partner}}=d+(u-v)/d$, with $u$ bounded
and $|v|\le1$, on the good event
\[
 |R_i|=o(b_*),\qquad
 |R_i|\le C b_* e^{\beta u}(1+|u|/d^2)+
          C b_*(1+|x|)\exp(-k^c)                                  \tag{16}
\]
where the second bound applies to all $u$. In fact it holds
without any restriction on the partner by (8) and the crude bound
on $B_i/b_*$ above. For the first bound it suffices to check bounded
$l$, then integrate by the same domination. For $|z|\ge1$ and
$t\ge0$, the numerator $hy-rZ$ of the argument at $F(y)$ is
$(1-r)hd+O(h/d+1/(d\sqrt{1-t^2}))\to\infty$.
For $t<0$ use
$B_i(y)\le(1-P_{\mathrm{partner}}(y))/P_i(y)=o(1)$.
For $0<|z|\le1$ the preceding mean value estimate applies with
$Z=d+O(1/d)$, hence $B_i(y)=o(b_*)$. At $z=0$ the residual vanishes
identically. All little-oh estimates relative to $b_*$ or $A$
are understood to vanish exactly at zero.

For $v>1$ we can already bound the residual contribution in (7).
On the good event and $u\ge-d^2/2$, labels with
$u_j<-L(1+u_-)$ satisfy $|R_j|\le\varepsilon H$ by (8) and (9)
for a fixed large $L=L_\varepsilon$ (use the actual
$ce^{-Cu_-}$ slope). For the others, including $I$, we claim
\[
 E\max_{i:u_i\ge-L(1+u_-)} |R_i|^2/H=o(A).
\]
On failure of the good event or $u<-\eta d^2$ for any fixed
$\eta>0$ this holds even over all labels by (13), the global slope,
and the superpolynomial bounds. Else choose $\eta<1/(2L)$ and
split $u_-$ into bins $[m,m+1)$. Sum over $i$, integrating
$u_i\ge-L(m+2)$ against $k\phi(d+u_i/d)/d\le Ce^{-u_i}$.
The envelope in (14) is independent of all other rows, which for
$m\ge1$ must stay below $d-m/d$, costing at most
$C\exp(-c e^{m/2})$. The bin contribution is therefore bounded by
$C_L b_*^2\rho^{2\theta}\exp(C_L m-c e^{m/2})$ since $2\beta<1$.
This proves the claim. By Cauchy–Schwarz against $H$ and then
$\varepsilon\downarrow0$, the far part costs at most
$o(J)+o(\sqrt{AJ})$ in (7). Equivalently its ratio to
$J+\sqrt{AJ}$ tends to zero.

## Near ties and the smoothing test

For $0<v=d(T_I-T_j)\le1$ let
\[
 {\cal R}_\Lambda(B)=E\sum_{j:0<v\le1}(B_{Ij}-\Lambda g_{Ij})_+.
\]
We use the integration rule [(18) of the two-block proof](TWO_BLOCK_SIMPLEX.md).
In coordinates $u,v$ let $D_0$ bound the summed pair density
before imposing $\mathcal B$ and let $g_{ij}\ge H_0 v$. If the
remaining event including $\mathcal B$ has probability at most $P$
and the restricted test has $L^p$ norm at most $M$, $p>2$, with
all bounds uniform in $v$, then the contribution per $du$ to
$\Lambda{\cal R}_\Lambda$ is bounded by
\[
                        C_p D_0 M^2 P^{1-2/p}/H_0.                \tag{17}
\]
Indeed integrate the minimum of $MP^{1-1/p}$ and
$M^p/(H_0\Lambda v)^{p-1}$ against $d(\Lambda v)$, for
$\Lambda>0$.

We use three classes of tests.

* $1$ and $w'(T_l)|Y|/(d^2s)$, $l=i,j$, where $Y$ is any unit
  linear functional on the enlarged space, possibly chosen for
  each label.
* $|R_i|+|R_j|$.
* For equivariant $\psi_i$ of squared norm $1/k$, put
  $c_0=\sqrt r$, $H_i^*=T_{c_0}\psi_i$, and take
  $B_{ij}=G_0(H_j^*-H_i^*)/\sqrt s$.

We verify that the integral of (17) is $O(1)$ for the first class,
$o(A)$ for the second, and $O(1)$ for the third. For the third
the same-row contribution is $o(1)$, and the integrals on distinct
rows have uniformly removable tails in $u,\Lambda v$.

Here are the smoothing estimates. Write $T_i=\langle e'_i,(W,N)\rangle$
for unit $e'_i$, and $E_i$ for averaging along $e'_i$. With $K_{c_0}$
the scalar Mehler kernel and $N_*(x)=\sigma^{-1/2}e^{\beta x^2/2}$,
put
\[
 F_i(x)=\sqrt k\int K_{c_0}(x,y)\psi_i(y,\cdot)\,d\gamma(y)/N_*(x),
 \qquad V_i(x)=T_{c_0}^{\perp e'_i} F_i(x).
\]
Then $H_i^*|_{T_i=x}=N_*(x)V_i(x)/\sqrt k$.
As in [(21) of the two-block proof](TWO_BLOCK_SIMPLEX.md),
$\|F_i(x)\|_2\le1$ with bounded first derivative in $L^2$.
Choose $c_0<c_1<1$, $\beta'=c_1^2/(1+c_1^2)<1/2$ and if necessary
decrease the $p$ in (17) to at most $1+c_1^{-2}$.
For different rows
\[
 \|E_j V_i(x)\|_p\le C,\quad
 \|[(1-E_j)V_i(x)]_{T_j=y}\|_p
              \le C k^{-1/2} e^{\beta' y^2/2}.                    \tag{18}
\]
Indeed $T_{c_0/c_1}^{\perp e'_i}F_i(x)$ has bounded gradient energy
by Hermite expansion. The $k-2$ directions $e'_j$ outside the row
are in one stabilizer orbit and their frame operator has norm at
most two by (5). Thus each directional derivative has squared norm
$O(1/k)$. Use scalar Poincaré and then apply $T_{c_1}$ by its
scalar kernel norm in the pinned direction and by hypercontractivity
in the remaining directions. In any unit direction perpendicular
to $e'_i$, without an orbit bound we can still evaluate $V_i(x)$
at value $Z$ in that direction at $L^p$ cost $C e^{\beta' Z^2/2}$,
by the same argument without centering.

For different rows pin $x=T_i=d+u/d,\ y=T_j=x-v/d$.
The density is $k(k-2)\phi(x)\phi(y)/d^2$ for the average over
these ordered pairs. In (17) take
$P\le\Phi(x)^{n-2}$ by other rows, and on failure of the good event
one can include a superpolynomial factor by taking the square root
of both bounds. For the first class
\[
 M\le C(1+|x|/d)e^{\beta u_+}
\]
by conditioning a unit Gaussian on two independent coordinates.
For the third class (18) gives
\[
 M\le C e^{\beta(x^2-d^2)/2+C|x|/d}
                     (1+k^{-1/2} e^{\beta' x^2/2}).
\]
For the second use (14) at both pins on the good event with
$x\ge0.9d$, since each partner residual coordinate $Z$ still has
its unconditional law. Otherwise use (13).
The global slope suffices on failure of the good event or $x<0.9d$.
Indeed $D_0 M^2/H_0$ is bounded by $k^C e^{-c x^2}$ there before
including $P$, with a factor $b_*^2$ for the second class, since
$\beta+\beta'<1$. Else use (9), the density bound
$Ce^{-2u-u^2/d^2+|x|/d}$ and $k^{-1}e^{\beta'd^2}\le C$.
The positive tail is then integrable with exponential decay, and the
negative tail costs at most $C\exp(Cu_--c e^{u_-/2})$ after $P$.
For the second class the factor $b_*^2\rho^{2\theta}=o(A)$ persists.
On compact $u$ intervals the two bounds giving (17) show the
uniform tail assertion in $\Lambda v$ for the third class on the
good event.

For the **same row**, $-1<t<1$, change coordinates to
$x=d+u/d$ the midpoint, $T_i=x+a,\ T_j=x-a$, $a=v/(2d)$.
Now the summed density is
\[
 \frac{k}{2\pi d^2\sqrt{1-t^2}}
       \exp\left(-\tfrac12(1+h^2)x^2-\tfrac12(1+h^{-2})a^2\right). \tag{19}
\]
The two conditional residual coordinates for pinning either
member second are $hx\pm a/h$ in the respective orthogonal
directions. Here $1/(hd)=o(1)$. For the third class consequently
\[
 M^2\le C\exp\left(\beta(x^2-d^2)+C|x|/d+\beta'' h^2x^2\right),
 \qquad \beta'<\beta''<1/2 .
\]
For the first class use
$M\le C(1+|x|/d+h|x|/d)e^{\beta u_+}$ by conditioning first
on $T_i$ then on its orthogonal partner coordinate. For the second,
(16) applies on the good event and (13) everywhere.
Use $P\le\Phi(x+1/(2d))^{n-1}$ with the same superpolynomial
allowance upon failure. The crude estimates for (17) now cost
at most
\[
       k^C (1-t^2)^{-1/2} \exp[-c(1+h^2)x^2]
\]
before the probability factor, retaining $b_*^2$ for the second
test. Its $du$ integral costs only a polynomial even when
$t\to-1$ since $1+h^2=2/(1+t)$ and $1-t\ge 1/d^2$. This disposes
of the bad event and $x<0.9d$.

For $x\ge0.9d$ use (9). For the first and third tests the bound
before $P$ is at most
\[
 \frac{C}{d\sqrt{1-t^2}}
       \exp[-c h^2 x^2-c u_+ + C u_-].
\]
Indeed $2\beta<1$ and $\beta''<1/2$ leave slack for the displayed
polynomials and $C|x|/d$. The first factor times the exponential
in $h^2 x^2$ tends uniformly to zero since
$1/(d\sqrt{1-t^2})=(1+h^2)/(2hd)$ and $hd\to\infty$.
This proves the claimed negligible integral. For the second test
we need the full density. For $t\ge-1/2$, (19) is bounded by
$C q\exp[-u+3u_-]$ using $d\sqrt{1-t^2}=(1+t)hd$,
$h^2\le3$ and Mills' ratio. For $t<-1/2$ the bound is
$C k^{-1}e^{-u}$ since $h^2>3$ and $x\ge0.9d$ absorb the
possibly large prefactor. The second estimate of (16) and $P$
give an integrable majorant after division by $A$, and the first
gives convergence to zero. At $t=-1$ pin just $T_i=v/(2d)$,
$T_j=-T_i$ with summed density $k\phi(v/(2d))/(2d)$. All other
rows must have maxima below $1/(2d)$, giving exponential smallness
against the polynomial costs of the global bounds. This completes
the verification of (17) for the three test classes.

## Removing the linear directions and recovering the stability

The inequality
\[
 E\sum_{j:0<v\le1} f_j B_{Ij}
             \le\Lambda G_0 J+{\cal R}_\Lambda(B)
\]
holds for every $\Lambda>0$. By (17), minimizing the upper bound
$\Lambda G_0 J+C_k/\Lambda$ gives $O(\sqrt J)$ for the first
class and $o(\sqrt{AJ})$ for the second. This proves the residual
estimate of (7) by the far bound above. For the first class the
far transfers also cost $O(\sqrt J)$ by Cauchy–Schwarz against
$H$, since
$\max_i e^{\beta u_i}\max_l |Y_l|/d$ has bounded moments of some
order greater than two for any $k$ unit linear probes $Y_l$ by
Hölder and the union bound. In particular $e=O(\sqrt J)$ and
the equivariant columns
\[
 m_i=E[D_i w'(T_i)W]/(ds),\qquad m_N=E[D_i w'(T_i)N]/(ds)
\]
have norm $O(d\sqrt J/k)$. The second quantity is independent of
$i$. For the first choose a unit maximizing probe per label and
use transitivity of the norms, summing over both ends of each
transfer.

The linear part of the smoothed test requires the following
alignment, where $\widetilde m_i=(m_i,m_N)$.
\[
      P_{(e'_i)^\perp}\widetilde m_i=m_*+o(\sqrt J/k)              \tag{20}
\]
for a common vector $m_*$. To prove it, differentiate (6) at the
fitted maps (5). The space of all pairs of equivariant maps on
$E,F$ is linear, with squared norm
\[
             \|U\|_{\rm HS}^2/(2n)+\|V\|_{\rm HS}^2/(2(n-1))
                          =a^2+b^2 .
\]
Thus we are on its unit sphere. Ties are null, $w'$ bounded.
When $b=0$ the term $bN/\sqrt n$ in the derivative contributes
zero by independence, even for one-sided variations, since
$m_N=0$ there. For $b>0$ the derivative of $b$ in direction
$\dot V$ is $\langle V,\dot V\rangle_{\rm HS}/(2(n-1)b)$.
Writing $M$ for the map with columns $m_i$, stationarity on the
sphere gives a scalar $\lambda$ with
\[
 M|_E=\lambda U,\qquad
 M|_F=\frac{n}{n-1}(\lambda-m_N/(b\sqrt n))V .
\]
At $b=0$ the second equation reads $M|_F=0$. Indeed the derivative
apart from its sign and common scale is
$\langle M|_E,\dot U\rangle+\langle M|_F,\dot V\rangle+
k m_N\dot b/\sqrt n$, and both restrictions themselves intertwine.
Evaluating this linear form at $(U,V)$ gives $k\lambda$ and hence
$|\lambda|\le C d\sqrt J/k$. Subtracting $\lambda e'_i$ from
$\widetilde m_i$ now leaves the common vector
$(k^{-1}\sum_j m_j,m_N)$ up to $O(d\sqrt J/(k\sqrt n))$ in norm.
The first component of this vector is invariant and orthogonal to
all centered score directions. Its projection onto $e'_i$ thus
costs at most $|m_N|/\sqrt n$. This proves (20).

It remains to estimate $Q$. As in [the final pair test of TB2](TWO_BLOCK_SIMPLEX.md)
pass to a subsequence with $Q/(sJ)$ bounded below positively, since
subsequences tending to zero need no estimate. Take the third test
with $\psi_i=T_{\sqrt r}D_i/\sqrt Q$. Transitivity gives its required
norm. On distinct rows with fixed $u$ and $v\to0$, by (18) and
the derivative bound for $F_i$,
\[
 B_{ij}=e^{\beta u} B^0_{ij}+o_{L^2}(1),\qquad
 B^0_{ij}=E_i V_j(d)-E_j V_i(d).
\]
Here $N_*(d)/\sqrt{ks}\to1/G_0$ and
$k^{-1/2}e^{\beta'd^2/2}\to0$. The constant terms of $V_i(d)$
all coincide. For any linear coordinate $Y$ perpendicular to
$e'_i$, regression gives
\[
 E[Y V_i(d)]=
 \frac{\sqrt k}{N_*(d)\sqrt Q\,\phi(d)}
                  E[D_i w'(T_i)Y].
\]
Indeed condition the smoothed endpoint on $T_i=d$, move the scalar
density to the other endpoint and regress $Y$ with multiplier $r$.
Since $\phi(d)\sim d/k$, the multiplier of (20) is $O(k/\sqrt J)$.
Thus the linear parts agree to $o(1)$ in norm. The parts of degree
at least two have norms at most $c_0^2=r$ by the smoothing of
$F_i(d)$. Their mean squared difference over ordered labels in
different rows is at most $2k r^2/(k-2)$ by expanding the sum over
all ordered labels. Projection by $E_iE_j$ is contractive, and
reversal negates the difference. It follows for uniform ordered
different-row pairs that
\[
                 \mathbb E_{ij} E[(B^0_{ij})_+^2]\le r^2+o(1).
\]

For clarity the sharp pair integral is as follows. In
$\Lambda{\cal R}_\Lambda$ put $v=l/\Lambda$, letting
$k,\Lambda\to\infty$. At fixed $u\in\mathbb R$ and $l>0$,
the density tends to $e^{-2u}$. In $\mathcal B$ the two partners
can be omitted with error $o(1)$ in probability since $hd\to\infty$.
By (11), (18) and the uniform $L^p$ bound, the integrand in mean
is bounded above to $o(1)$ by
\[
 e^{-(2-\beta)u}
       \mathbb E_{ij} E[1_{\mathcal B_0}(B^0_{ij}-\beta l)_+],
\]
where $\mathcal B_0$ asks only that the other rows stay below
$d+u/d$. Its probability tends to $\exp(-e^{-u})$ and its joint
probability with a copy at any fixed noise parameter in $(0,1)$
tends to the square of that limit, by the same two-column calculation as in (2).
Thus each fixed positive Hermite degree of the indicator has norm
tending to zero. The other factor has bounded $L^2$ norm and
bounded gradient energy by the fixed smoothing, orthogonal
projections and Lipschitz truncation, so its squared tail above
degree $m$ is $O(1/m)$. Hence the indicator may be replaced by its
limiting mean, uniformly over pairs. These pointwise upper bounds
integrate on compact rectangles by the same bounded moments and
dominated convergence of the positive excess. By (17) the tails
can be discarded. Integrating the nonnegative major term on the
full strip first in $l$ and then in $u$ gives
\[
 \limsup \Lambda{\cal R}_\Lambda(B)
       \le \frac{r^2}{2\beta}\Gamma(2-\beta)=G_0 r/2 .
\]
Since $\sqrt Q=\langle D,H^*\rangle$, (10) bounds the far
contribution by $o(\sqrt{sJ})$ via self-adjointness. Thus
\[
 G_0\sqrt{Q/s}\le o(\sqrt J)+\Lambda G_0J+{\cal R}_\Lambda(B).
\]
Taking $\Lambda=\sqrt{r/(2J)}$ proves the first assertion of (7).

Finally
\[
 1-S(f)/s=1-P_k(t)+2J-2E\langle D,R\rangle-Q/s
          \ \ge\ (c-o(1))A+(2-2r-o(1))J .
\]
Any violating sequence or sequence of nonstandard ties at unbounded
counts was covered by this argument. Both coefficients are eventually
positive, forcing $t=0$ and $f=C$ almost surely. At $t=0$, (5)
restricts isometrically to $\mathbf1^\perp$ in the original input,
since the dummy coordinate is common. Conversely such embeddings
attain $s$. This proves EP1.

## Evidence and scope

This is an internal analytic proof, with the same imported preprint
inputs for the initial localization and small-set estimate as in
[TB2](TWO_BLOCK_SIMPLEX.md#proof-inputs-and-scope), and the same
voting transfer for the inequality. The conditional score here is
different, and single partner ties are estimated separately.
The threshold is ineffective. A uniform relative gap when an
embedding is missing is impossible by (1) at $t=-1$ in the
$n$-dimensional within-row representation.
It uses no finite computation. There has been no external review or
formal verification.
