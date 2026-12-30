# Transitivity on labels and the Gaussian simplex

**TS.** Fix $0<r<1$. For all sufficiently large $k$ depending only
on $r$, let a group act transitively on $k$ labels and orthogonally
on any finite dimensional real space. Every measurable equivariant
probability vector on that standard Gaussian space satisfies
\[
                            S(f)\le s_k(r).
\]
Here $S(f)=\sum_i E[f_i(X) f_i(Y)]$ for standard Gaussian inputs
of cross covariance $rI$, and $s_k(r)$ is agreement of the largest
of $k$ independent Gaussian coordinates under the same noise.
Equality holds exactly for the winners of intertwining simplex
embeddings, up to null sets.

There is also a quantitative transfer. Write
$\mathfrak d(f)=1-S(f)/s_k(r)$. For any fit (F) of
[TC](TRANSITIVE_COVARIANCE.md) with distinct scores and winner $C$,
\[
              \mathfrak d(f)\ \ge\ c_r\mathfrak d(C)
\]
for a constant $c_r>0$ uniform in the rule, representation and
transitive action at all sufficiently large $k$. The factor can
be taken to be $1-o(1)$ along sequences with $\mathfrak d(C)\to0$.
This comparison is one-sided. The rule itself may have a much
larger deficit.

This is an internal proposed proof of the affirmative answer to
[Lu v1, Question 40.4](https://arxiv.org/pdf/2612.31389), p. 206.
Theorem 22.1 there assumes transitivity on unordered pairs.
We use the earlier location results of that preprint through
[TC](TRANSITIVE_COVARIANCE.md) and [EC](TRANSITIVE_CLUSTERS.md).
The [hierarchical proof](HIERARCHICAL_SIMPLEX.md) gives a separate
argument on trees and [GW](GREM_WINDOW.md) evaluates the two-level
transition. Here the high neighbors need not form blocks.

The issue is a deficit that can vanish much faster than the leading
agreement. We use two different cutoffs on scaled correlations.
A fixed cutoff controls the mass of bad events and all nonlinear
estimates. A moving cutoff allows pairwise density calculations
on more edges in the linear comparison. Three further estimates are
essential.

1. [Noisy hits](TRANSITIVE_HITS.md) makes the remaining positive
   edges cheap across columns by increasing the noise correlation
   and moving an isolated target towards the origin.
2. [Steering](TRANSITIVE_STEERING.md) puts a lower bound on
   the loss when a high neighbor is present and all ordinary
   competitors lose. This can cost a small power of the original
   probability. We keep power savings in the other errors.
3. [Transfer](TRANSITIVE_TRANSFER.md) uses smoothed surface measures
   on actual ties to handle arbitrary nonlinear competitors.

## Two cutoffs

Suppose there is a sequence of violations or nonsimplex ties,
$k\to\infty$. Use the notation of EC, with $B=1$ initially.
TC through (C8) gives a fit and the Gumbel limit, and EC through
(E1), (E11)–(E12) gives distinct scores, separation
$d^2(1-c_*)\to\infty$, and vanishing scaled moments of all fixed
positive orders. We have
\[
 A=\delta+D/k+l^2\to0,\qquad A\ge k^{-1+\epsilon_0},
 \quad T=\log(1/A),\quad d=\bar\Phi^{-1}(1/k),
\]
where $\delta$ is the positive hit probability at the pin $d$,
$D$ the degree at $|z_{ij}|>1$, $z_{ij}=d^2c_{ij}$ off the diagonal
of the normalized covariance, and $l^2$ the weak row sum of $z^2/k$.
The lower bound holds for some fixed $\epsilon_0>0$ by EC.
Put $\alpha=1/(1+r)$, $\beta=1-\alpha$, $G_0=\Gamma(\alpha)$,
$s=s_k(r)$, $x=d+u/d$, $y=d+v/d$, $a=e^{-u}$, $a'=e^{-v}$,
$G(u)=e^{-a}$. Use $W_k=k\varphi_r(x,y)/(sd^2)$ and $\lambda(u)=k\phi(x)/d$.

Fix a small $\kappa>0$ and use the moving cutoff $L=\kappa T$.
Write $W_i=\{j\ne i:|z_{ij}|\le L\}$, $N_i$ for the remaining
other labels. With $q_c=\bar\Phi(d\sqrt{(1-c)/(1+c)})$, put
\[
 V=l^2+\sum_{1<z_{ij}\le L}q_{c_{ij}},\qquad P=V+A^{1+\xi}.        \tag{1}
\]
All row quantities are independent of $i$. Here $\xi>0$ will be
sufficiently small after choosing $\kappa$. We prove
$1-S(C)/s\gtrsim P$ for the fitted linear winner $C$.

We record the power conventions. The notation $O_*(A^p)$ below
means $O(A^{p-C\kappa})$ for some fixed constant $C$ independent
of sufficiently small $\kappa$. Only finitely many such losses
occur, with $r,\epsilon_0$ fixed. In particular any fixed power
of $1+T$ or $\exp(C L)$ can be included. We will also use **strict**
power improvements $O(A^{1+c})$ where $c$ may depend on the
chosen $\kappa$. Such improvements cannot absorb a general
$\exp(C L)$. In comparisons involving heights take
\[
       -\tau T\le u,v\le K T                                      \tag{2}
\]
with fixed $K$ large depending on $r$ and then $\tau>0$ sufficiently
small after $\kappa$. Losses $\exp(C\tau T)$ are allowed against
strict improvements by decreasing $\tau$. Further decrease $\xi$
below all final strict improvements, below the exponent of (T1)
and below $\epsilon_0/(1-\epsilon_0)$, shrinking $\epsilon_0$
into $(0,1)$ first.
The upper height is at most $K'd$ in unscaled units since $T\le\log k$.
We spell out the tail removals below.

By the transport estimate (H6) of noisy hits,
$\sum_{z>L}z^p/k=O(A^{1+c})$ at any fixed $p>0$.
Indeed its proof gives a strict power even in the remainder:
above $\log(1/\delta)$ take an even moment larger than $500p$
in Hölder, and for correlations above $2/3$ use the two distinct
powers of $k$ there. Likewise (H1) there gives
\[
 \Pr(\exists j:z_{ij}>L,\ Y_j>d\mid X_i=d)=O(A^{1+c})             \tag{3}
\]
at any specified fixed cross correlation below one. In that proof
use $A$ as the larger bound throughout. In (H2) the discarded
positive tails have a fixed power gain in $k$ by the explicit
exponents, (H3) has a power gain, and both translation margins
are constant multiples of $T$ on nonempty ranges. Only finitely
many fixed correlations are required here.

For $1<z\le L$ we have $kq_c\gtrsim\exp(z/(1+c))$ and
$kq_c\lesssim\exp(z)$ by Mills' inequalities. In particular
$P=O_*(A)$. The odd tensor inequality (H7) of noisy hits gives
\[
 \sum_{j\ne i}|z_{ij}|^p/k=O_p(P)\quad(p=2,3,4,\ldots),\qquad
 |N_i|/k+\Big|\sum_{j\in W_i}z_{ij}/k\Big|=o(P).                 \tag{4}
\]
Indeed use the next higher odd moment to control negative tails
and $d^{2p}/k=o(P)$ at every fixed order. The signed sum uses
row sums one. Moreover $D/k=O(V)+o(A^{1+\xi})$ by the same
argument with the explicit positive tail bound. Thus (T1) holds.
The absolute first row moment on $W_i$ is $O(\sqrt A)$ by
Cauchy–Schwarz on the fixed weak part and (4) elsewhere.

## Ordinary pin estimates

Write $F(u)=\Pr(\max T_i\le x)$, $p(u)$ for survival of the other
rows at the pin $T_i=x$, and $p^*(u)$ for survival on $W_i$ only.
Let $J_b(u,v)$ be the unconditioned two-column maximum cdf at
correlation $0\le b\le b_0<1$, taking $b_0>r$ fixed. Denote the
two-column conditional survival on $W_i$ at row $i$ pinned to
$(x,y)$ by $p_b^*(u,v)$. The superscript here uses the moving
cutoff only. Write $F_0=\Phi(x)^k$, $p_0=\Phi(x)^{k-1}$
and $J_b^0=\Phi_b(x,y)^k$ for the iid quantities.

We give details of conditioning used in the proof. A fixed number
of pins from mutually moving-weak rows, at values $O(d)$ in one
or both columns, have bounded inverse covariance. Choose $\kappa$
small for the maximum number of rows used here (eight suffice).
Indeed the within-row blocks have least eigenvalue at least
$1-b_0$ and all other entries are $O(\kappa)$. Delete the
pinned rows and their moving neighborhoods, and optionally the
same sets for a bounded number of additional rows. The difference
of remaining survival from unconditioned survival on all rows is
\[
                            O_*(A).                               \tag{5}
\]
All estimates in this section are on (2), and uniform in $b$.
To prove (5), deletions initially cost $O(A e^{\tau T})$ by
marginals. Couple random full pin rows to the prescribed ones,
retaining residuals, as in EC (E3). Truncations of random pins
at a sufficiently large multiple of $d$ cost arbitrarily small
inverse powers, also in derivative integrals. Scaled shifts at
each remaining row $j$ are bounded by $C\sum_p|z_{pj}|$, summed
over pin rows. Scaled marginal boundary densities along the
segment are $O_*(1/k)$ by the normal formula. This proves first
a crude $O_*(\sqrt A)$ bound.

For the signed improvement differentiate in the shifts. The
boundary density in the first column differs from $\phi(x)/d$
by $O_*(\sum_p|z_{pj}|/k)$ by regression (and likewise at $y$).
Replace the remaining survival by the unconditioned survival
times the probability of the other coordinate in the boundary
row passing given this boundary alone. With the partner law
initially kept conditional on all pins, the error is
$O_*(\sqrt A/k)$ **after multiplication by the scaled boundary
density**. Indeed delete its neighborhood, condition on the partner
and use the crude estimate. The partner distribution itself
changes by $O(\sum_p|z_{pj}|)$ in total variation, by the
bounded inverse and the normal formula. In the product with the
shift velocities this last error costs $O_*(A)$ by (4).
For clarity, the following bounds justify restoring the neighborhood.

* In the boundary column the original conditional hit at $x$
  costs $O(A e^{C\tau T})$ by EC (E4) on positive neighbors,
  and marginal tails on negatives. This includes all fixed
  exceptional neighbors. Old pins are weak to each retained
  neighbor and to the boundary row, so coupling them back to
  random values given that boundary moves heights by $O(L/d)$.
  Applying (E4) at the lowered threshold costs $\exp(C L)$:
  the standardized shift times the starting threshold is
  $O(L)$ since $c\ge0$. Use the lowered marginal for negatives.
* In the opposite column this bound is $O_*(A)e^{u_+}$ for a
  first-column boundary, absorbed by its factor $e^{-u_+}$
  in the density. This is the partner-height calculation after
  (H8) of [HT](HIERARCHICAL_SIMPLEX.md), with
  $h=\min(d,x,y)$ and the same $O(L/d)$ shift. That calculation
  only uses the one-row union bound (E4), not the block structure.

The surviving leading coefficient in each column is common to
all $j$. Its sum against velocities costs $O_*(A)$ by (4), since
extra deletions remove $O(kA)$ entries of magnitude at most $L$.
All density and partner errors use (4) and Cauchy–Schwarz. This
proves (5). In the same proof retaining the **exact** marginal
changes with the partner constraints costs $O_*(A^{3/2})$ for
the remaining error: replace survival outside the boundary
neighborhood using (5) instead of the crude bound, and multiply
by the absolute velocity average $O(\sqrt A)$. Here the partner
probability is kept under its actual pins. The estimate applies
when moving one full row from random to prescribed, outside its
deleted neighborhood. The integrated marginal changes are then
the differences of unpinned and pinned one-row probabilities.
As in EC, identities involving rectangle derivatives can be
regularized first. At fixed $k$ one may pass to the endpoint
with the labeled neighborhoods fixed, since all small pin inverses
used in these estimates remain bounded.

Put
\[
   B(u)=\sum_{j\in W_i}[\bar\Phi(h_{c_{ij}}x)-\bar\Phi(x)],
 \qquad h_c=\sqrt{(1-c)/(1+c)},\qquad
   \mathcal L(u)=p^*(u)-p(u).
\]
We have $|B(u)|+\mathcal L(u)\le O_*(A)$ by (4), Taylor expansion
through the linear term in $z$ and the hit bound above. Thus
\[
                 F/\Phi-p=F B+\mathcal L+E_1,\qquad
 |E_1|\le C e^{u_-}(|N_i|+1)/k+O_*(A^{3/2}).                    \tag{6}
\]
This follows from the one-row calculation and initial deletion
by marginal union. In particular (E7) of EC, $F'=\lambda p$,
gives $F-F_0=O_*(A)$, by integrating up to $K T$ with tail
$O(e^{-KT})$. All these arguments in a single column hold on
the entire interval (2).

The corresponding two-column formula is
\[
 p_b^*(u,v)=J_b(u,v)[1-B(u)-B(v)]+E_2,\qquad
 |E_2|\le C(e^{u_-}+e^{v_-})(|N_i|+1)/k+O(A^{1+c}).             \tag{7}
\]
Indeed in the marginal changes the joint upper-tail difference
has a sum $O_*(A k^{-c_0})$ for a fixed $c_0>0$. At common row
correlation $c=z/d^2$ the two thresholds are $h_c x,h_c y$,
and first and second $z$ derivatives of their joint tail are
$O_*(k^{-1-c_0})$ by differentiating the density or the thresholds.
For example both thresholds are at least
$d-C(L+\tau T)/d$, and the Gaussian sum tail has exponent
$-d^2/(1+b_0)+O(L+\tau T)$, absorbing polynomial factors in $d$
by decreasing $c_0$. Use the common signed linear term and (4).
All terms of size $(|N_i|+1)/k$ in (6) and (7) have arbitrary
lower-tail decay after integration against the other survival
factors, or can themselves be given this decay as follows.
In an initial deletion pin a violating row, discard its fixed
neighborhood and the other deleted rows, then couple to random
values. All remaining shifts are $O(1/d)$, so arbitrary decay
follows by the secant estimate in EC since only $o(k)$ rows were
deleted. For the factor $F/\Phi-F$ use $F$ directly. Consequently
these errors integrate to $o(P)$ by (4).

## The unconditioned cross covariance

For $Q_b(x,y)=\Pr(Z>x,Z'>y)$ at correlation $b$ put
\[
             M_b=k\sum_{j\in W_i}(Q_{bc_{ij}}(x,y)-Q_0(x,y)).
\]
Here $M_b$ depends on both heights. We claim
\[
 J_b-J_b^0=F(u)F(v)-F_0(u)F_0(v)+J_b^0 M_b+\text{error}.          \tag{8}
\]
The error is $O(A^{1+c})$ on (2) plus
$C_N e^{-N\max(u_-,v_-)}|N_i|/k$ for every fixed $N$.
In particular $J_b-J_b^0=O_*(A)$ there.

Interpolate the cross correlation $t$ from zero to $b$.
For the diagonal the derivative is $k\varphi_t(x,y)$ times the
survival given one full row. This survival differs from $J_t$
by $O_*(A)$ by (5) and restoration of the neighbors at their
own thresholds. The coefficient is $O_*(k^{-c_0})$ by the sum
estimate. The same replacement holds at independence of rows.

On positive edges $z_{ij}>L$ assume $x\le y$ by reversal. Pin the
first scalar at $x$, drop first-column survival, and condition the
second column on its value $z$ in the pinned row. Write $H(z)$
for the probability of some hit above $y$ among these positive
neighbors given that value. Summing the cross derivatives and
keeping only their other positive-neighbor constraints costs at
most
\[
       k\phi(x)\int H'(z)\int_0^b\phi_{\sqrt{1-t^2}}(z-tx)
                                                   \,dt\,dz .    \tag{9}
\]
Indeed each coefficient $c_{ij}$ is the threshold speed in
the residual rectangle. This estimate follows also by first
regularizing, with $dH$ in place of the derivative. The inner
integral is at most $C/d$ by the fixed lower variance bound.
Choose $b_0<b_1<b_2<1$. Up to $z=b_1 x$ the variation is
at most $H(b_1 x)$, bounded by twice the noisy hit at correlation
$b_2$ with both thresholds $x$, by monotonicity. By (3) and
(E4) this is $O(A^{1+c} e^{2u_-})$.
For larger $z$ integrate by parts against each decreasing
density. Since $H(z)\le C e^{C u_-} A\exp(x(z-x)_+)$ by (E4)
starting at the pin $x$, the cost before the factor $k\phi(x)$
is bounded by the integral in $t$ of
\[
 C e^{C u_-} A\int_{b_1x}^\infty
 (1+|z-tx|)\phi_{\sqrt{1-t^2}}(z-tx)
           \exp(x(z-x)_+)\,dz .
\]
This is exponentially small relative to $e^{C u_-}A$ in $d^2$,
since $z-tx\ge(b_1-b_0)x$ and the tilted part gives
$\exp(-(1-t)^2x^2/2)$ by completing the square. This proves the
required power saving after multiplying by $k\phi(x)\le C d e^{u_-}$.
For negative edges $z_{ij}<-L$ the integrated absolute cost is
$\le C e^{u_-+v_-}|N_i|/k$ by the independent pair tail.
Retain arbitrary lower-tail decay by deleting the fixed neighborhoods
of both pins. Their inverse covariance is bounded since $t\le b_0$,
and all remaining shifts are $O(1/d)$.

On $j\in W_i$ the scaled absolute derivative weights sum to
$O_*(\sqrt A)$ by the weak density calculation. Replace remaining
survival after deleting both neighborhoods by $J_t$ using (5),
retaining the two partner constraints. To restore the neighborhoods
there is an extra issue: a row may neighbor both pins. We give
the weighted estimate explicitly.

### Shared neighbors

In one column, say the first, the first pin is row $i$ at $x$
and the other pin is row $j$ in the second column at $y$. For
deleted rows outside the moving neighborhood of $i$, only
neighbors of $j$ need restoration. Couple the first pin back to
random values given the second. Its effect on these rows is
$O(L/d)$, so the partner-height bound after (5), now starting
at the second pin, suffices with the factor $e^{-v_+}$ from
its density. For **all** neighbors of $i$ the following argument
deals with shared rows.

Fix $i$ and use a standard transverse vector $X$ for the column
pinned at $x$. Let $E$ be the event of a first-column hit among
the moving neighbors of $i$. It has probability $O_*(A)$.
For a correlated transverse vector $Y$ at parameter $t$, adjoin
a fresh independent scalar along $t_i$, obtaining a full standard
input $\widetilde Y$. Conditional on the original first pin,
the actual second column uses instead a scalar $Z$ of law
$N(tx,1-t^2)$ independent of the transverse vectors. We require
\[
 \sum_{j\in W_i}\frac{|z_{ij}|}d\,
       \frac{\Pr(E,\ Y_j^{\rm actual}\in dy\mid T_i=x)}{dy}
                        =O_*(A^{1+c_2})                          \tag{10}
\]
for a fixed $c_2>0$. This times $k\phi(x)/d$ bounds the desired
cost. Truncate $Z$ and the fresh scalar at $K''d$, losing any
prescribed inverse power by the bounded transverse densities.
At the boundary in the actual column, $\widetilde Y_j$ lies
within $C L/d$ of $y$.

Discard boundary pieces where $j$ has a fixed exceptional
neighbor in $\widetilde Y$ above $y-(C L+4)/d$. Dropping $E$,
their total cost is $O_*(A^{3/2})$. Indeed compare the law of
the full $\widetilde Y$ at the transverse pin in direction
$(t_j-c_{ij}t_i)/\sqrt{1-c_{ij}^2}$ to its law at
$\widetilde Y_j=y$. The two unit directions differ by $O(L/d^2)$.
Rotate one to the other in their span, using the same scalar
residual there. On a residual of magnitude at most $K''d$ the
vector displacement is $O(L/d)$, uniformly for every score.
Thus the conditional failure probability is $O_*(A)$ by (E4)
and negative marginal tails. The pin density divided by $d$ is
$O_*(1/k)$, and $\sum_{W_i}|z_{ij}|/k=O(\sqrt A)$.

Thicken each retained boundary outwards by $[0,1/d]$ in the
transverse pin direction in $Y$, holding $X,Z$ and the fresh scalar
fixed. The conditional Gaussian density changes by at most a constant
factor on first truncating the $X$ projection in that direction at
$K''d$ (the omitted joint density is arbitrarily small polynomially).
The Jacobian for the unstandardized pin is bounded. The new label
is above $y-(CL+2)/d$ in $\widetilde Y$ and has no fixed exceptional
neighbor above that level. Thus the sum in (10) is bounded up to
constants and the discard error by $E[1_E R(\widetilde Y)]$,
where $R$ sums $|z_{ij}|$ over these isolated high $j\in W_i$.
We have $E R^2=O_*(A)$ by the marginal and weak pair density
bounds, using (4) and the first absolute moment. Hypercontractivity
gives the bound $\Pr(E)^{1/(1+t)}\|R\|_{1+t}$, since the added
scalar is independent. This proves (10) with any
$0<c_2<1/(1+b_0)-1/2$. Reversal handles the other column.

After these replacements the off-diagonal weak derivative is
$J_t$ times the signed sum of the boundary factors including
partners. Dropping the partners from this signed sum costs
$O_*(A k^{-c_0})$ for some $c_0>0$. Indeed at row correlation
$z/d^2$ the omitted factor, before multiplication by $z$, is
$k^2/d^2$ times the two-boundary density times the probability
of partner failure. It and its first $z$ derivative are
$O_*(k^{-c_0})$: the relevant three coordinates include both
columns of a row and one coordinate of another. Their covariance
at zero is a two-column pair times an independent scalar. The
density and its derivative on changing $z$ cost $\exp(C L)$
times a polynomial in $d$ on a sufficiently large box, by the
fixed-dimensional inverse formula. The two entries at one row
give the sum exponent used in (7), the singleton gives another
$k^{-1}$ up to $O_*$ factors. Truncate larger partners by
Gaussian tails. Now apply the signed first and absolute second
moment estimates (4).

The remaining sum is $M'_t=O_*(A)$ by the same Taylor argument
without the partner failure. Consequently $J_t-J_t^0=O_*(A)$
by integrating the derivative difference, using (6) at $t=0$
and absorbing the diagonal coefficient $O_*(k^{-c_0})$.
Thus the diagonal difference costs $O_*(Ak^{-c_0})$ and $J_t$
in the weak derivative can be replaced by $J_b^0$, since
$|J_t^0-J_b^0|=O_*(k^{-c_0})$ by its diagonal derivative.
This proves (8).

## A rare deletion against a smoothed maximum

We need an error smaller than $P$ when subtracting the event
counted by $\mathcal L(u)$ with the other column still present.
The diagonal in (8) can be much larger than $P$ even for iid
rows. A second-moment estimate alone would lose precision here.

At the two pins write $B_u^*,B_v^*$ for the indicators of
ordinary survival on their respective transverse spaces, and
$E_u$ for ordinary survival with a deleted neighbor beating the
pin. We claim, for transverse correlation $r$,
\[
       E[1_{E_u} T_r B_v^*]=\mathcal L(u)p_0(v)+O(A^{1+c}).       \tag{11}
\]
Here the expectation is on one standard transverse input and
$T_r$ acts on that space. The assertion includes the reversal.
We have $\Pr(E_u)=O_*(A)$ and $p^*(v)=p_0(v)+O_*(A)$ by (6).
Choose $b_0>r$ close enough to one that $b_0>r^2$, and a fixed
small $\lambda_0>0$ depending on $r,b_0$. If $A\ge k^{-\lambda_0}$,
(7)–(8) on the diagonal of the height variables at correlation
$b_0$ give
\[
            \|T_{\sqrt{b_0}}(B_v^*-p^*(v))\|_2^2=O_*(A),
\]
since the iid covariance is $O_*(k^{-c_0})$. Choose
$\lambda_0<c_0$. Hypercontractivity at $r/\sqrt{b_0}$ then
gives (11) by Hölder with a norm of order strictly above two.

Suppose $A< k^{-\lambda_0}$, so fixed powers of $d$ cost
$A^{-o(1)}$. We prove (11) by controlling the gradient on a
convex restriction. It suffices to do so for
$x\le(1+\epsilon)d$ with $\epsilon>0$ sufficiently small.
For larger $x$, the error bounded by $2\mathcal L(u)$ already
has integrated cost $O(A^{1+c})$ by (E4), monotonicity and
$e^{-\alpha u}$. Thus in that range (11) is understood only
after integration. Let $s_j=(t_j-c_{ij}t_i)/\sqrt{1-c_{ij}^2}$
for $j\in W_i$. Restrict the input to
\[
           \mathcal K=\{\langle s_j,X\rangle\le(1+2\epsilon)d
                                               \ (j\in W_i)\}.
\]
It contains $E_u$ for small $\kappa$, and its complement has
mass $O(k^{-c_\epsilon})$ by the union bound. The thresholds of
$B_v^*$ are $h_{c_{ij}}y\ge (1-O(\kappa+\tau))d$.
For $h=T_r B_v^*$ the derivative formula is
$\nabla h=-rd\sum s_j D_j$, with $D_j$ the conditional density
of the standardized coordinate at its boundary divided by $d$,
times remaining survival. The unit normals are distinct by
separation for fixed cutoff, but for the moving cutoff they
may coincide. In that case retain just the tightest constraint
for each common normal. Opposite normals have distinct boundaries.
The formula follows by translating the residual Gaussian and
integrating over the facets. On $\mathcal K$ each $D_j\le k^{-c_r}$
by the gap between conditional mean and threshold, taking
$\epsilon,\kappa,\tau$ small in that order. Also
$\sum D_j\le C_r$ globally by the disjoint outward tubes of
length $1/d$ on a convex polyhedron, exactly as in (H13)
(with unit normals, nearest-point projection recovers the facet).

For pairs with $|z_{jl}|\le1$, $j\ne l$, use
\[
 d^2|\langle s_j,s_l\rangle|
 \le C(|z_{jl}|+|z_{ij} z_{il}|/d^2).
\]
Use the crude $d^2$ for the other distinct pairs. For $p\ge4$,
boundedness of the sum of the $D_j$ and Cauchy–Schwarz show that the
integral of $|\nabla h|^p$ over $\mathcal K$ is bounded by
\[
 C_p d^{C_p}\left(k^{-c_r p/2}+
     E\left(\sum_{j\ne l} w_{jl}D_jD_l\right)^{p/4}\right),
\quad
 w_{jl}=1_{\{|z_{jl}|>1\}}+
       \min(1,z_{jl}^2)+z_{ij}^2/d^4+z_{il}^2/d^4.               \tag{12}
\]
Indeed the diagonal in $|\nabla h|^2$ is bounded on $\mathcal K$
by $C d^2 k^{-c_r}$. For the other terms apply Cauchy–Schwarz
with weights $D_jD_l$, using
$|\langle s_j,s_l\rangle|^2\le C w_{jl}$. This accounts for
the exponent $p/4$.

Here is the high-moment bound. Apart from an arbitrarily small
inverse polynomial error in the integrals, replace $D_j$ by a
constant times the conditional probability of landing in the
outward tube of its facet. Indeed truncate all input projections
at $K''d$ so the density comparison holds also in the required
direction. Outside this box use the uniform summed bound.
Use two conditionally independent draws, and the bounded function
which assigns the weight $w_{jl}$ to their pair of disjoint tubes
and zero otherwise. Its unconditional mean is $O_*(A)$.
For fixed weak $jl$, the probability of the two high coordinates
is $O_*(k^{-2})$ by the two-variable density (the residual
correlation differs from $r^2c_{jl}$ by $O(L^2/d^4)$).
Sum the weights by (4). For fixed exceptional pairs count
only the event of **some** such pair. Restore random scalars
in direction $t_i$ with correlation $r^2$ to the two draws.
With probability at least $1/2$ both scalars have magnitude
at most $d$, independently of the transverse vectors, so both
original scores then exceed $d-C(L+\tau T+1)/d$. The noisy hit
bound (H2)–(H5) of [noisy hits](TRANSITIVE_HITS.md) gives
$O_*(A)$ by lowering the simultaneous threshold (for negative
edges use the independent pair tail). This proves the mean bound.

The two draws jointly have maximum linear correlation
$\rho_*=\sqrt{2r^2/(1+r^2)}<1$ with the input: their standardized
sum has that correlation and the difference is independent.
Consequently by hypercontractivity the $p/4$-moment of the
conditional weighted probability is
\[
 O_*\left(A^{(p/4)/(1+(p/4-1)\rho_*^2)}\right).
\]
Choose $p$ fixed large enough that this exponent exceeds one
and the diagonal in (12) also saves a power of $A$.
Thus the conditional measure on $\mathcal K$ has
$E_{\mathcal K}|\nabla h|^p=O(A^{1+c})$.

For clarity, the standard Gaussian conditioned on any convex body
of positive measure satisfies
$\operatorname{Var}_{\mathcal K} f\le E_{\mathcal K}|\nabla f|^2$.
For bounded smooth $f$ with bounded first two derivatives, apply
Prékopa's theorem on $\mathcal K$ to
$\exp(-|x|^2/2+t f(x)-t^2(|\nabla f(x)|^2+\varepsilon)/2)$
on a small interval around zero. For bounded third derivatives
the logarithm is jointly concave there by the Schur complement,
uniformly with fixed $\varepsilon>0$. Differentiate the logarithm
of the integral twice at zero and let $\varepsilon\downarrow0$.
Approximation suffices for the powers below. Applying this
inequality to $|h-E_{\mathcal K}h|^{p/2}$ and iterating gives
$\|h-E_{\mathcal K}h\|_p\le C_p\|\nabla h\|_p$ on that body.
Indeed the variance term is at most
$(p/2)^2\|h-E_{\mathcal K}h\|_p^{p-2}\|\nabla h\|_p^2$,
and the squared mean uses the previous $p/2$ norm. Take $p$
a sufficiently large power of two. The change from conditional
to unconditional mean costs $O(k^{-c_\epsilon})$ by boundedness.
Hölder against $1_{E_u}$ proves (11).

## Collecting the loss

All errors $O(A^{1+c})$ above retain a strict power after integration
on (2), by the choice of $\tau$ and $W_k\le C e^{-\alpha(u+v)}$.
We clarify the other tail conventions. Below $-\tau T$ survival
in any actual winner integral has arbitrary decay by monotonicity
and the secant estimate of EC. Indeed $p(u)$ is nondecreasing
and $p(u)\int_u^{u+1}\lambda(t)dt\le F(u+1)$ for negative heights.
For $x<d/2$ use monotonicity and the original Gaussian density,
with arbitrary polynomial savings. Above $K T$ use the same
lower-tail bound in the other coordinate and exponential decay
in the high one. These give $o(A^2)$ by choosing $K$ large.
For one-column terms in (E7) the same estimates apply to $F/\Phi$
as there, using the common dummy for $x<-d$.
Thus (E7) can be used without boundary errors. On (2) we have
$\mathcal L\le C A e^{C u_-}$ and $p-p_0=O_*(A)$.
These estimates justify replacing factors of $F_0$ by $p_0$
up to errors $O_*(1/k)$, and dropping quadratic differences.
For instance $J_b^0-\Phi_b(x,y)^{k-1}=O_*(1/k)$, and
$J_b^0-p_0(u)p_0(v)=O_*(k^{-c_0})$ by the diagonal derivative.

The true pinned joint survival is $p_r^*$ minus the two terms
of (11) and its reversal, up to $O_*(A^{2\alpha})$ for simultaneous
deletion by transverse hypercontractivity. Substituting (6)–(8)
and subtracting iid pinned survival gives after integration
\[
 S(C)/s-1=2\int K_k(u)(p(u)-p_0(u))\,du
               +\iint W_k J_r^0 M_r\,du\,dv +o(P),              \tag{13}
\]
where the double integral uses (2) and $K_k$ is as in (E7).
For example the first-column terms before integration are
$[F(u)-F_0(u)-F(u)B(u)-\mathcal L(u)]p_0(v)$, which gives
the stated difference by (6). Applying (E7) to the first term
of (13) yields
\[
 1-S(C)/s=2\int g_k\mathcal L+
   2\int_{(2)} g_k F B
       -\iint_{(2)} W_k J_r^0 M_r+o(P).                           \tag{14}
\]
The single integral with subscript (2) uses just the interval
for $u$. Extending the deletion term to all heights costs $o(P)$:
for negative $u$ use survival of the fixed weak competitors
(which the moving-weak set contains) and for positive $u$ use
$g_k\le K_k\le C e^{-\alpha u}$.

### The signed ordinary terms

The last two displayed integrals in (14), with their signs, are
bounded below by $c_r V-o(P)$. Here are details accounting for
the moving range. Subtract the linear term in $z$ from each
summand of both $B$ and $M_r$. This costs $o(P)$ by (4), since
after multiplication by $k$ the linear coefficients are bounded
by $C e^{C\max(u_-,v_-)}$ and the remaining cdfs have arbitrary
lower-tail decay. The centered contributions from one edge,
multiplied by $k$, on bounded $z$ equal
\[
             \alpha^2[r(e^z-1-z)-(e^{rz}-1-rz)]+o(z^2).          \tag{15}
\]
Indeed the respective limits before height integration are
$a(e^z-1-z)$ and $aa'(e^{rz}-1-rz)$ by the normal density
formula through two derivatives as in the paired comparison.
The weights give $2\int g G a=\alpha\beta$ by EC (E7) and
$\int e^{-\alpha u}G(u)a\,du/G_0=\alpha$.
The derivative bounds for dominated convergence follow also
by differentiating $\bar\Phi(h_c x)$ and the two-entry upper
tail using $\partial_c Q_c=\varphi_c$: on each bounded $z$
interval the scaled derivatives cost $C e^{C\max(u_-,v_-)}$.
The actual $g_k$ is bounded by $C e^{-\alpha u}$ and converges
to the strictly positive $g$ of (H11) in HT. Thus (15) is
strictly positive away from zero, with positive quadratic
coefficient there.

For $1\ll z\le L$ the first centered integral per edge is at
least $c q_c-C(1+z)/k$ by restricting its positive tail term
to $[-1,0]$, using the same integrated bounds on the subtractions.
The absolute second one is at most
\[
            C k^{-1}\big[1+z+\exp(rz/(1+rc))\big].
\]
Indeed bound the joint upper tail by its value at the lower
threshold $\min(d,x,y)$ using the bivariate density at the corner
times $C/d^2$, by integration of its decreasing exponential tangent.
The height loss is at most $e^{C\max(u_-,v_-)}$.
Since $k q_c\gtrsim\exp(z/(1+c))$, the ratio of this last
error to $q_c$ vanishes uniformly as $z$ grows.
For large negative $z$ both centered integrals cost at most
$C(1+|z|)/k$ by the independent tails. Beyond any fixed large
negative cutoff $-R$ this costs $O(P/R^2)$ in total by (4)
at power three, with a constant independent of $R$. On the
remaining negative compact (15) gives nonnegativity up to
$o(P)$ by (4). Taking $R\to\infty$ proves the lower bound,
with a uniform positive coefficient on the contributions to $V$.

If $V\ge A^{1+\xi}$, (14) now supplies the required multiple of
$P$. Otherwise (4) and its proof give $\delta\sim A$. Apply
(S1) of steering at the **fixed** cutoff one with exponent
$\xi/2$. Any hit it counts is still a deletion at the moving
cutoff unless a row with $1<|z|\le L$ beats the pin.
For $u\ge0$ the positive edges cost at most the corresponding
sum of $q_c$, at most $V$. Negative edges cost at most $D/k$
since each has conditional tail at most $1/k$. By (4) and
$g_k(u)\le C e^{-\alpha u}$ the integrated cost is
$O(V)+o(A^{1+\xi})$. Thus in this case
$\int_0^\infty g_k\mathcal L\ge A^{1+\xi/2}-O(A^{1+\xi})$.
This proves $1-S(C)/s\gtrsim P$ in both cases.

Finally (T3) of transfer and $J\ge0$ contradict the supposed
violations or nonsimplex ties. The simplex attains equality by its
definition. Under Lu's (35.1) the corresponding limiting voting
comparison for each sufficiently large fixed label count follows
by Lemma 35.3 there, as in [TB3](TWO_BLOCK_SIMPLEX.md).

## Transfer of the size of the deficit

First take any sequence with $\mathfrak d(f)\to0$.
For any chosen fit we have the same location conclusions as at
the start of the proof by TC through (C8) and EC through (E1)
and (E12). We claim
\[
                 \mathfrak d(f)\ge (1-o(1))\mathfrak d(C).        \tag{16}
\]
It suffices to prove this on a further subsequence of every
subsequence with $\mathfrak d(C)>0$. Keep cutoff one and pass
to a limit for $\log(1+D)/\log k$ and for the largest positive
correlation (zero if there is none).

* If the degree exponent has positive limit, $A\ge k^{-1+\epsilon_0}$
  holds directly for some $\epsilon_0>0$. This is the only use
  of the exceptional-degree consequence of a violation in the
  proof above. Thus (14)–(15) and steering give
  $\mathfrak d(C)\gtrsim P$. Transfer (T3) gives
  $\mathfrak d(f)\ge\mathfrak d(C)+(2-2r)J-o(P+J)$.
* If $D=k^{o(1)}$ with $D\ge1$, use the scale $A_{\rm EC}$ of
  EC (E2) in the two cases for the limiting correlation.
  EC (L) or (E10) gives $\mathfrak d(C)\gtrsim A_{\rm EC}$.
  In the expansion at the end of EC, retain this exact deficit
  before using its lower bound. Equations (R3)–(R5) give
  $\mathfrak d(f)\ge\mathfrak d(C)+(2-2r)J-o(A_{\rm EC}+J)$.
  Those estimates use the location, fit stationarity and the
  subpolynomial degree hypothesis, all present here.
* On a subsequence with $D=0$, use (C1) and (C9) of TC instead,
  with scale $\eta^2$ and the ordered score of that proof.
  The mixed bound there is $o(\eta^2+J)$ and
  $\mathfrak d(C)\gtrsim\eta^2$.

In each case $J\ge0$ and $2-2r>0$, proving (16).
The winner of a fit with distinct scores is itself equivariant,
so TS gives $0\le\mathfrak d(C)\le1$. If there were no uniform
$c_r>0$, there would be a sequence at unbounded counts with
$\mathfrak d(C)>0$ and $\mathfrak d(f)/\mathfrak d(C)\to0$.
Then $\mathfrak d(f)\to0$, contradicting (16). Likewise any
failure of (16) by a fixed factor when $\mathfrak d(C)\to0$
would imply $\mathfrak d(f)\to0$. This proves both assertions.

For a two-level fit in the notation of [GW](GREM_WINDOW.md)
with $n,m\to\infty$ the following bounds result.

* At finite $h\to H$, $\liminf\mathfrak d(f)\ge c_r(1-R_r(H))$.
  Above the window, at $h\to-\infty$, the bound is $c_r$.
* Below the window, at $h\to+\infty$, the full leading **loss**
  from the linear calculation is a lower bound up to $1-o(1)$.
  For $d^2t\to\infty$ this is
  $2\int g(u)G(u)D_t(u)\,du+o(D_t(0))$ by
  [HT (H15)](HIERARCHICAL_SIMPLEX.md). For bounded $d^2t$
  use (C1) at the normalized covariance. The loss is then
  comparable to $d^4t^2/n$ for positive $t$.

The count threshold and the power savings are ineffective. The
argument is for fixed positive correlation strictly below one.
It neither treats arbitrary balanced partitions without symmetry
nor classifies nontransitive actions. It uses preprint inputs as
specified in the linked proofs. There is no independent mathematical
review, formal verification or numerical proof.
