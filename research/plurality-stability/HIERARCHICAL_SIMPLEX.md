# Simplex optimality for nested equal blocks

Fix $0<r<1$. A regular rooted tree here has at least two children
at every internal node, with the branching number depending only on
the level. The $k$ leaves are the labels. Allow **all** branching
numbers and the depth to vary with $k$.

**HT.** For all sufficiently large $k$ depending only on $r$, an
equivariant measurable Gaussian probability vector for the full
tree automorphism group satisfies $S(f)\le s_k(r)$.
Equality requires an intertwining regular simplex winner almost
surely, and such winners attain equality. The input may be any
finite dimensional real orthogonal representation. More generally
it suffices that the action is transitive and some fit (F) of
[TC](TRANSITIVE_COVARIANCE.md) has covariance constant on pairs
with a given depth of last common ancestor. For linear winners
one can use their own normalized scores. No monotonicity or sign
constraint on these covariances is assumed.

In particular this answers [Lu v1, Question 40.4](https://arxiv.org/pdf/2612.31389)
for $S_m\wr S_n$, uniformly in both factors, and for iterated
wreath products. The full tree action has one orbit of pairs per
depth. Lu's Theorem 22.1 assumes a single orbit of unordered pairs.
The limiting voting comparison at each sufficiently large fixed $k$
follows under (35.1) from Lu's Lemma 35.3 as in
[TB3](TWO_BLOCK_SIMPLEX.md). The [general transitive argument](TRANSITIVE_SIMPLEX.md)
uses a separate comparison for linear winners. HT does not rely
on that argument.

For two positive levels with $n,m\to\infty$,
[the window calculation](GREM_WINDOW.md) gives the transition law
for the linear winner. Below the critical window, when $h\to+\infty$
in that calculation, the leading agreement ratio tends to one.
The work here is at the smaller scale of the deficit. Two facts are useful.

* Within a subtree, count excess high leaves beyond the first.
  This count telescopes over all branchings. A split of the children
  at each node, followed by Gaussian hypercontractivity, makes
  distinct-leaf hits in different columns cheaper than these excess
  hits in one column.
* On a transfer to a close competitor, require the competitor to
  lead its own block. The discarded mass is cheap after smoothing.
  Moving the competitor a little further out then gives disjoint
  Gaussian regions. This controls the test at ties without a bound
  on the number of related directions.

## Reduction and quantitative statement

Use [EC](TRANSITIVE_CLUSTERS.md) and TC, including their imported
inputs and notation. Thus $s=s_k(r)$ is the agreement of the iid
Gaussian winner, $d=\bar\Phi^{-1}(1/k)$, $\sigma^2=1-r^2$,
$\alpha=1/(1+r)$, $\beta=1-\alpha$, $G_0=\Gamma(\alpha)$,
$x=d+u/d$, $y=d+v/d$, $\lambda(u)=k\phi(x)/d$,
$G(u)=\exp(-e^{-u})$ and $W_k(u,v)=k\varphi_r(x,y)/(sd^2)$.
The scores $T_i=t_i\cdot U$ have covariance $R$ with diagonal and row
sums one, including the independent common dummy of variance $1/k$.
Write $c_{ij}=R_{ij}$ and $z_{ij}=d^2c_{ij}$ off the diagonal.

Consider a sequence with $k\to\infty$ and $\liminf S(f)/s\ge1$.
By TC through (C8) fits eventually exist and $S(f)/s\to1$.
For any fit the scaled maximum converges to the standard Gumbel,
$\eta^2=k^{-1}\sum_{j\ne i}z_{ij}^2\to0$, and the winner $I$ agrees
with a draw from $f$ with probability tending to one. For linear
winners TC through (C20) gives the same location on their own scores.
We also use EC (E12), vanishing of every fixed positive scaled
off-diagonal moment. These deductions use the maximum limit only,
before any degree bound. In particular Lu v1, Theorem 17.1 under
(17.1), gives (17.4) and uniformly integrable high counts as in EC.
Coincidences are eventually impossible and
$d^2(1-\max_{i\ne j}c_{ij})\to\infty$ by EC (E1).

Fix a sufficiently large **constant** $B=B(r)$. If all $|z_{ij}|\le B$,
use TC. Otherwise choose the largest subtrees at whose root the
between-child value has $|z|>B$. These disjoint blocks partition the
leaves. Write $M$ for the block size, $\nu=M/k$, $L_i$ for the leaves
outside the block of $i$, and put
\[
 \begin{split}
 l^2&=k^{-1}\sum_{j\in L_i} z_{ij}^2,\qquad
 \delta(u)=\Pr(\text{some other leaf of the block exceeds }x\mid T_i=x),\\
 \Delta&=\delta(0),\qquad A=l^2+\nu+\Delta .
 \end{split}                                                     \tag{H1}
\]
The cross-block entries are constant on each pair of blocks and
$|z_{ij}|\le B$ there. At least $M/2$ labels per row are exceptional,
so $\nu\to0$. Also $\Delta\to0$. Indeed the incident high labels on
exceptional edges have expected count tending to zero by (17.4) and
uniform integrability. Pairs inside the block with $|z|\le B$ cost
$O_B(\nu)$ in expected high pairs. Integrate on $-1\le u\le0$ and use
monotonicity of $\delta$ by regression. If $M<k^{\varepsilon(r,B)}$
use EC directly. Below we assume $M\ge k^{\varepsilon(r,B)}$.

We prove along such sequences
\[
 1-S(C)/s\ \ge c_r A,\qquad
 1-S(f)/s\ \ge c'_r A+(2-2r-o(1))J,                             \tag{H2}
\]
eventually, where $C_i=1_{\{I=i\}}$ and $J$ is the nonnegative
ordered score cost defined below. The second assertion uses (F).
The estimates will hold for every sufficiently large fixed $B$,
with constants allowed to depend on this choice. The linear estimate
only uses the location conclusions above. Together with TC and EC
this excludes every sequence of violations or nonsimplex ties,
which proves the asserted uniformity.

## The cost of duplicates

We first show, with absolute constants,
\[
                 \nu\le C e^{-cB}\Delta .                         \tag{H3}
\]
If $N$ counts leaves of a block above $x$, then
\[
 E(N-1)_+=\nu D(u),\qquad D(u)=\int_u^\infty\lambda(a)\delta(a)\,da .
                                                                    \tag{H4}
\]
Count the high leaves other than the highest. In particular
$D(0)\le\Delta$ because $\delta$ decreases and
$\int_0^\infty\lambda(a)\,da=1$. In a subtree of size $P\ge2$ write
$v_0$ for the variance of the mean score. It is the common covariance with this
mean, and the residuals are independent of it. If $P v_0\ge1$,
the maximum is stochastically bounded above by the equicorrelated
maximum at correlation $t=(Pv_0-1)/(P-1)$. Indeed apply
[Mulgund v2, Theorem 1.1](https://arxiv.org/pdf/2609.28452v2)
to the residuals standardized to unit variance ($v_0<1$ by absence
of coincidences), then add the
independent mean. The regular simplex residuals give exactly that
equicorrelation. Consequently the expected excess count is at least
that in the equicorrelated system, since its first moment is fixed.

In this last system use $T=\sqrt t Z+\sqrt{1-t}X$ for a leaf,
with independent standard normals. Given $Z$, let $p$ be its
upper tail at $d$. For $P$ independent trials the expected excess
is at least $cPp\min(1,Pp)$, by summing
$p[1-(1-p)^j]$ over $0\le j<P$. Under the tilt by $p/\mathbb E p$,
$Z$ has its law given $T>d$, hence is at least $\sqrt t d$ with
probability at least $1/2$. There $p\ge\bar\Phi(d\sqrt{1-t})
\ge c k^{-1}\exp(td^2/2)$ by Mills' bounds. Thus, tiling the
whole block by these subtrees and using superadditivity of the
excess,
\[
                  \Delta\ge c\min(1,(P/k)\exp(td^2/2)).
\]
For positive block-root correlation $c_0$ take $P=M$, $v_0\ge c_0$
by nonnegative variance of child-mean contrasts. For negative
$c_0$ and $b$ children take $P=M/b$ and use
$v_0\ge(b-1)|c_0|$ by nonnegative variance of the parent mean.
Then $b\le 1+d^2/B$, so in both cases $P/d^2\to\infty$
by $M\ge k^{\varepsilon(r,B)}$, and $t\ge v_0/2$ eventually.
Since $\Delta\to0$ and
$b^{-1}\exp((b-1)B/4)\ge c\exp(B/4)$ for large $B$, this proves (H3).

Write $w=\max(u_-,v_-)$ for the largest negative part.
Throughout $d/2\le x,y\le Kd$ for any fixed large $K$,
\[
       \delta(u)+D(u)\le C e^{C u_-}(\Delta+\nu).                 \tag{H5}
\]
For positive correlations this follows from EC (E4) with
$b_j=d\sqrt{(1-c_{ij})/(1+c_{ij})}$, all eventually larger than
one. For nonpositive correlations use $M\bar\Phi(x)$, then integrate.
The same upper bound for the hit holds with the competitor threshold
lowered by $O(1/d)$, by the same calculation (use the marginal
threshold before standardizing for negative entries). On $u\le0$
we have $\delta(u)\ge\Delta$.

### Two noisy hits in a block

For two columns at any fixed correlation $0<b<1$, put
$\gamma=b/(1+b)$. Let $P_{\ne}$ be the chance in a specified
block of hits above $x,y$ at **different** leaves. Then
\[
 \nu^{-1} P_{\ne}\le C_b e^{C_b w}
       [\nu+\nu^{1-2\gamma}(\Delta+\nu)^{2\gamma}].              \tag{H6}
\]
Assign a pair to its last common ancestor. For a node of size $P$
let $e_u$ be the expected excess number of hit children above $x$
beyond the first, zero if none hit. Summed over the internal nodes
of a block these expectations telescope to $\nu D(u)$, and
likewise to $\nu D(v)$ at $y$.

If the between-child covariance $c$ is nonpositive, the hit events
in different children in different columns have joint probability at
most the product. Interpolate their cross covariance from zero to
$bc$ entrywise along the segment. Every two-boundary derivative
of the joint cdf is nonnegative, and the same difference applies
to the joint hit probability. Thus the sum over ordered children is
at most $C e^{2w}(P/k)^2$.

For $c>0$, subtract a common Gaussian of variance $c$ from the
covariance model at this node. Each child covariance minus the
constant matrix $c\mathbf1\mathbf1^\top$ is positive semidefinite by
the child-mean contrast test and independence of its centered part. Hence children
are conditionally independent given the common normal $Z$, with
identical laws. Use correlated copies of $Z$ at correlation $b$.
For $a\ge2$ children and conditional child hit probability $p_u(Z)$
write $F_u=\min(1,a p_u)$. Then
\[
                E F_u\le C e^w P/k,\qquad E F_u^2\le C e_u .
\]
The second inequality follows from the same binomial excess bound.
Give each child a fair independent color. A distinct-child pair
has probability $1/4$ of the prescribed two colors, so the node's
contribution is at most $4 E F_u(Z)F_v(Z')$ by independence across
children. Gaussian hypercontractivity and interpolation between
first and second moments give
\[
 4\|F_u\|_{1+b}\|F_v\|_{1+b}
      \le C e^{2w}(P/k)^{2(1-2\gamma)}(e_u e_v)^\gamma
\]
as an upper bound. Over all nodes $\sum(P/k)^2\le2\nu^2$ since
the sizes halve or better. Hölder with exponents reciprocal to
$1-2\gamma,\gamma,\gamma$, followed by (H4)–(H5), proves (H6).
The constants here are independent of $B$ and of the depth.

## Interactions between blocks

We compute the agreement to relative error $o(A)$, keeping the
error from (H6) separate. Introduce a covariance path by multiplying
all cross-block entries by $t\in[0,1]$, keeping whole blocks unchanged.
This is a convex interpolation between independent blocks and the
given law. Take the tensor product with the fixed column correlation
matrix. Write $F=\Phi_r(x,y)$, and $L_c,M_c$ as in EC (L).
Thus $L_c=\Phi_r(h_c x,h_c y)$ for $h_c=\sqrt{(1-c)/(1+c)}$,
and $M_c$ is survival of both rows in both columns at row correlation
$c$. Write $P_t$ for unconditioned two-column survival outside the
block of $i$, and $P^*$ for that same survival at $t=1$ given row
$i$ at $(x,y)$. We claim
\[
 \begin{split}
 P^*-P_0={}& F^{k-2}\sum_{j\in L_i}(L_{c_{ij}}-F)\\
 &+\tfrac{k-2}{2} F^{k-3}\sum_{j\in L_i}(M_{c_{ij}}-F^2)+o(A).
 \end{split}                                                     \tag{H7}
\]
The error here and in the following expansions is integrated against
$W_k(u,v)\,du\,dv$. We give the estimates because the number of leaves
removed by one conditioning can be almost linear.

### Conditioning at different blocks

Work on $d/2\le x,y\le Kd$. Outside the upper cutoff the
Gaussian density absorbs any fixed polynomial cost for sufficiently
large $K$. Below $d/2$ use survival of the outside competitors
at that cutoff, by monotonicity in a pinned winner height, or
unconditioned survival for unpinned columns. Both beat every power
by the estimates below. We use $W_k\le C_r e^{-\alpha(u+v)}$.

With any fixed number of blocks removed, one- and two-column
unconditioned survival along the path tend to $G(u)$ and $G(u)G(v)$
on compact intervals. At independence of blocks the marginal
assertion follows by (H4)–(H5), and the joint assertion by
hypercontractivity on each block as in GW1. Interpolation of
cross-block edges costs $O_B(l)$ on compacts by the two-boundary
density formula of TC (C3). A deleted block costs $O(\nu)$ there.
The secant argument of EC gives bounds $C_N e^{-Nw}$ for every
fixed $N$, uniform in the path. This also applies with
any other fixed column correlation in $[0,1)$, including independent
noise replicas given the input.

Pin finitely many rows in different blocks at values of magnitude
at most $K'd$, in either or both columns. On deleting their blocks,
coupling to random pins moves every remaining scaled threshold by
at most $C\sum_p|z_{jp}|$ at leaf $j$, the sum over pinned rows,
except on an arbitrarily small inverse polynomial tail. This is
Gaussian regression with bounded inverse pin matrix. It gives the
same limits and arbitrary lower-tail decay by bounded shifts,
marginal densities and $k^{-1}\sum_{j\in L_p}|z_{jp}|\le l$.
For decay one may keep random pins of size at most $K'd$,
an event of probability at least $1/2$, independent of the residuals.

More precisely the difference from unconditioned survival before
deleting these blocks is
\[
  o(\sqrt A)\ \text{on compacts},\qquad C_{B,N}\sqrt A e^{-Nw}
                      \ \text{in absolute value on the box}.     \tag{H8}
\]
Indeed deleting whole blocks costs $O(\nu)$ with arbitrary decay
by pinning a single violating coordinate and using the other blocks.
For the shifts, interpolate from random pins to the prescribed ones
as in EC (E3). A boundary derivative has scaled density at most
$C_B e^w/k$. On compacts for column $u$ it equals
$k^{-1}(e^{-u}+o(1)+O_B(\sum_p|z_{jp}|))$. Its remaining survival
tends uniformly to the same unconditioned limit. To see this,
delete the new block first. To restore it, couple the old pins to
random values given this boundary. In the boundary column the
other leaves move by $O_B(1/d)$, so (H5) gives $o(1)$ failure.
In another column use the following quantitative bound.

Given one boundary at $x$, the partner height $Z$ is normal of
mean $b x$ and variance $1-b^2$, $0\le b<1$. Put $h=\min(d,x,y)$.
For positive siblings compare with the pin at $h$ and apply EC (E4).
A fixed downward shift $C_B/d$ is harmless. The extra hazard
exponent for $Z>h$ is at most $h(Z-h)$, since $2c/(1+c)\le1$.
Moreover
\[
 e^{-u_+} E e^{h(Z-h)}= e^{-u_+}
 \exp(bh(x-h)-(1-b)^2h^2/2)\le e^w .
\]
For negative siblings and $Z\ge0$ use marginal tails, and on
$Z<0$ integrate against at most a constant times standard normal
density there. The result, **excluding the partner itself**, is
a failure bound $C_B e^{Cw+u_+}(\Delta+\nu)$.
The partner itself passes with probability tending to one on
compacts, and is retained exactly in two-row derivatives below.
This reasoning tolerates any fixed $O_B(1/d)$ shifts.
After the replacement the leading terms in (H8) cancel to the
required order because
\[
 \left|k^{-1}\sum_{j\in L_i} z_{ij}\right|
                \le\eta\sqrt\nu=o(\sqrt A)
\]
by the row sum, and deleting further blocks costs $O_B(\nu)$.
The density errors cost $O_B(l^2)+o(l)$ by Cauchy–Schwarz.
Arbitrary decay follows before cancellation by dropping the new
block. This proves (H8). All rectangle identities may first be
applied after independent Gaussian regularization and renormalization,
then passed to the limit at fixed $k$ as in EC.

### Proof of (H7)

Use the weak-edge proof of EC (L) with whole blocks as the deleted
neighborhoods. The derivative of $P_t$ pins two scalar boundaries
in distinct outside blocks. The absolute coefficients including
the joint density sum to at most $C_B l e^{2w}$, with the additional
factor $e^{-u_+}$ for each boundary in column $u$ and likewise for $v$.
Condition on the full two rows, retaining their partner constraints.
Their heights may be truncated at a sufficiently large multiple of
$d$ with arbitrarily small inverse polynomial cost. After deleting
these blocks (H8) replaces the remaining survival by $P_t$ to
integrated cost $o(A)$. Restoring the siblings costs
$O_B(l(\Delta+\nu)^{3/4})=o(A)$. Indeed use the preceding failure
bound conditional on just the scalar pins, coupling away the other
pin in a different block. Combine its $3/4$ power with the $1/4$
power of the arbitrary survival decay. The boundary factors absorb
the positive height exponents. Thus up to this error $P'_t$ is
$P_t$ times the sum of $dM_{tc_{ab}}/dt$ over unordered cross-block
edges outside.

By Taylor expansion in $d^2c$ as in EC (L) this signed sum is at
most $C_B e^{Cw}(l^2+\eta\sqrt\nu+\nu)$ in absolute value.
Indeed the first-order coefficient is common, the row sum estimate
above applies and the second derivatives are bounded by
$C_B e^{Cw}/k^2$. The preceding errors before integration are
$o(A)$ on compacts and bounded by $C_{B,N}A e^{-Nw}$.
Also $|P_0-F^{k-M}|\le C_N(\Delta+\nu)e^{-Nw}$ by the independent
block comparison below. Hence $P_t-F^{k-3}=o(\sqrt A)$ on compacts
with $O_{B,N}(\sqrt A)e^{-Nw}$ domination. Substitution and
integration give the second term of (H7). Replacing the sum of
outside edges by $(k-2)/2$ times the row sum costs $O_B(\nu l)$
after integration by the absolute row bounds.

For $P^*-P_1$ interpolate the pin at $i$ from random to prescribed
as in EC (L), keeping regression residuals fixed. The summed absolute
density cost is now $O_B(l e^w)$ with the positive height factor
for the one new boundary. The same replacements apply with (H8)
and the sibling bound in its block. Integrating the two-column
marginal changes exactly gives the first term of (H7).

### Restoring the winner's block

Conditional on row $i$ at $(x,y)$, let $E_u$ be a hit by a sibling
in the first column and $\mathcal O$ survival outside the block
in both columns. On compact heights
\[
           \Pr(E_u,\mathcal O)=\delta(u)G(u)G(v)+o(A).           \tag{H9}
\]
To prove this, interpolate from independence of the sibling
residuals and outside residuals to their actual cross covariance.
For sibling $j$ and outside row $a$, that covariance in the same
column is $(1-c_{ij})c_{ia}$, with a further factor $r$ across
columns. The outside boundary density is $O_B(d/k)$. Given this
boundary, the conditional residuals of the siblings have the law
of
\[
             V_j+(1-c_{ij})\,q ,
\]
where $V$ is a centered Gaussian vector independent of the boundary
value, and $|q|\le C_B/d$. Indeed the regression vector is a scalar
multiple of $(1-c_{ij})_j$. Drop all other outside constraints.
The sum of sibling boundary densities with sibling survival and
weights $1-c_{ij}$ is the derivative in $q$ of the probability of
some $V_j>(1-c_{ij})(x-q)$. Its absolute value is at most
$C_B d$ times this probability. For a direct check, standardize
each residual. The threshold is $b_j=(1-c_{ij})(x-q)/\operatorname{sd}(V_j)$,
and its speed is $b_j/(x-q)$. For $c_{ij}\ge-1/2$ one has
$b_j=O(d)$, since the variance removed is
$O_B((1-c_{ij})^2/d^4)$. Use the maximal-margin partition in EC
(E4) and $\phi(b_j)/\bar\Phi(b_j)\le C(1+b_j)$. Omit
$c_{ij}<-1/2$ altogether from $E_u$ at cost $o(\nu)$ by the
marginal bound $M\bar\Phi(\sqrt3 x)$ on compacts.
The remaining probability is $O_B(\Delta+\nu)$ by coupling back to
a random outside pin of bounded magnitude with probability at least
$1/2$ and using (H5) with shifted threshold. Thus summing the
cross derivatives costs $O_B(l(\Delta+\nu))=o(A)$. This proves
(H9), also with $u,v$ exchanged. Both hits together cost
$(\delta(u)\delta(v))^\alpha=o(A)$ there by transverse
hypercontractivity. For an upper bound on agreement it suffices to
subtract the hits on compact boxes only. Their product approximations
have uniformly negligible tails relative to $A$ by (H5) and $G$.

### Independent block comparison and sign

Set $E_r=\nu+\nu^{1-2\beta}(\Delta+\nu)^{2\beta}$.
Write $P_0=H^{1/\nu-1}$, where $H$ is joint survival of one block.
By (H4) and (H6),
\[
 H-F^M\le\nu(D(u)+D(v))+C_r\nu E_r e^{C_rw}.
\]
Indeed relative to $1-M(1-F)$ the correction is excess number of
leaves hitting at least one threshold. It is at most the sum of the
two excesses plus the indicator of distinct hits across columns.
The iid correction costs $O(\nu^2 e^{2w})$ by pairs, which also
gives the corresponding absolute bound for the difference.
Taylor expansion of the power gives, in the integrated convention,
\[
 P_0-F^{k-1}\le G(u)G(v)(D(u)+D(v))+O_r(E_r)+o(A).               \tag{H10}
\]
The powers with up to two additional blocks removed after deleting
the winner’s block have arbitrary
lower-tail decay by the independent limit. Thus the quadratic error
is $O_r((\Delta+\nu)^2)$, passing from $k-M$ to $k-1$ costs
$O_r(\nu)$ and the first-order factor converges by domination.
In particular the constants multiplying $E_r$ here do not depend
on $B$. The same estimates give the absolute bound used after (H8).

Subtract the iid agreement integral with survival $F^{k-1}$.
By (H7) the cross-block contribution to $S(C)/s-1$ equals
$\sum_{j\in L_i}H_k(c_{ij})+o(A)$ with the exact function of EC
(L). It is at most $-c_{r,B}l^2+o(A)$ by the twice differentiated
paired calculation there. For the other terms (H9)–(H10) give a
loss at least
\[
 \frac{2}{G_0}\int e^{-\alpha u}G(u)(\delta(u)-D(u))\,du
                          -O_r(E_r)-o(A).
\]
Here and below cut the integrals off at $x=d/2$ on the left,
with superpolynomial error. We used the limit
$W_k\to e^{-\alpha(u+v)}/G_0^2$ on the terms of size $O(A)$.
Substitute (H4), interchange, and replace $\lambda(u)$ by
$e^{-u}$ at cost $o(A)$ by (H5) and domination. The lower limit
in the inner integral can be extended to $-\infty$ at the same
cost. The loss is therefore bounded below by
\[
 \begin{split}
 &2\int g(u)G(u)\delta(u)\,du-O_r(E_r)-o(A),\\
 &g(u)=\frac{a^\alpha}{G_0}
 \left[1-a^{1-\alpha}e^a\int_a^\infty t^{\alpha-1}e^{-t}dt\right],
 \qquad a=e^{-u}.
 \end{split}                                                     \tag{H11}
\]
The subtracted fraction is the expectation of $(1+Z/a)^{-\beta}$
for a unit exponential $Z$, as in EC (E7). Thus $g>0$ and the
interval $[-1,0]$ alone gives $c_r\Delta$. By (H3) we can choose
$B$ so that the error $O_r(E_r)$ consumes less than half of this.
Fix that choice before taking the sequence limit. This proves the
linear part of (H2).

## Nonlinear correction

Keep the notation of EC (R1)–(R5), now taking the entire block
minus $i$ as its neighborhood. Thus $C_i^*$ requires $i$ to beat
$L_i$ only. Given $T$, write $p_i,P_i$ for the density and cdf of
$Y_i$ in $Y=rT+\sigma N$, $N$ independent with covariance $R$,
and $\mathcal M$ for the cdf of $\max Y$. Use
\[
 h_i=\int p_i(y)\mathcal M(y)/P_i(y)\,dy,\quad
 g_{Ij}=G_0(h_I-h_j)/s,\quad J=E\sum_{j\ne I}f_j g_{Ij}/G_0,
 \quad Q=\|T_{\sqrt r}(f-C)\|_2^2.
\]
The reverse hazard orders $h_i$ by $T_i$. In this section $u=d(T_I-d)$
and $v=d(T_I-T_j)$ on transfers to $j$.

### Discarded transfers and price

Estimate (H5) and outside survival give the bound (E5) with
$O_\theta(A^\theta)$ for every fixed $\theta<1$ close to one.
The same bound holds for the probability of any label within $1/d$
of the maximum with a higher sibling. Indeed at its height $x$ use
(H5) and outside survival at $x+1/d$, interpolate as in (E5) and
sum the marginal densities. Thus on $0<v\le1$ we may keep just
different-block transfers whose target leads its block.

Here is a version of EC's price estimate avoiding a degree loss.
Choose $0<\zeta<1-r$, $y_0=\max(d,rT_I+\zeta d)$ and a sufficiently
large fixed integer $q$. For each block let $p_a^*(y)$ be its
conditional hit probability in $Y$ given the full input at threshold
$y$. Discard inputs where some $p_a^*(y_0)>1/(10q)$. Their probability
is $O_q(A)$. Indeed two independent noise draws given the input
then have a probability bounded below of distinct hits in that
block, because each individual conditional tail at $y_0$ is
$o(1)$ and one can select a single hit from the first draw.
Apply (H6) at $d$ and correlation $r^2$, summing over blocks.

On the retained inputs let $b$ be the first integer $b\ge0$ with
$\sum_a p_a^*(\max(y_0,d+b/d))\le1/2$. Then
\[
 \Pr(\text{retained},\, b>j)\le C_{q,B}e^{-qj/2}\quad(j\ge0).
                                                                    \tag{H12}
\]
On failure the sum of products on ordered distinct $q$-tuples of
blocks is at least $3^{-q}$ by successive deletion. Evaluate instead
at $d+j/d$ and expand by marginal union bounds. Each product uses
one row per block in independent noise draws, hence has expectation
at most $C_{q,B} k^{-q} e^{-qj/2}$ by the weak density estimate
of TC following (C9). This proves (H12). It also holds with two
different-block input pins of size at most $Kd$, by deleting those
blocks first (with the same constant $3^{-q}$ for large $q$).

By the reverse hazard argument following EC (R1),
$g_{Ij}\ge H_*\min(1,v)$ with $H_*=c\exp[-C(u_-+b)]$ for
$u_-\le d^2/2,\ b\le d^2$ and the universal alternative $c/(ks)$
everywhere. On retained inputs $H_*^{-1}$ has any required fixed
finite moment by choosing $q$ sufficiently large. The constants
in the slope are independent of $q$. The compact lower limit (C11)
holds on different-block pairs. Indeed the conditional noisy cdf
at $d+t/d$ tends in probability to $G(t)$ by the one- and two-replica
limits after deleting the two blocks. Their restoration costs $o(1)$
by the partner-height argument after (H8), applied at column
correlation $r$ under the input pins, including the pins themselves
by their individual noisy tails. This also proves the local
uniformity used in EC.

### Restriction of a smoothed function to competing heights

Here is the bound replacing high tensor powers in (C14).
Fix $T_i=x$, let $j\in L_i$, and in $t_i^\perp$ write
$v_j=(t_j-c_{ij}t_i)/\sqrt{1-c_{ij}^2}$.
On $T_j=y$ with $|x-y|\le1/d$, require $j$ to lead its own block
and all outside labels in $L_i$ to have height at most $y+1/d$.
Call this restriction $\mathcal D_j$. For $V=T_c F$ on the
transverse space, $0<c<1$, $2<p<1+1/c^2$, one has
\[
 \sum_{j\in L_i}\frac{\phi_{j\mid i}(y\mid x)}d
    E[1_{\mathcal D_j}|V|^p\mid T_i=x,T_j=y]
                      \le C_{p,c}\|F\|_2^p .                     \tag{H13}
\]
Here $\phi_{j\mid i}$ is conditional density. Factor
$c=c_1 c_2$ with $c_1<1$ and $p<1+1/c_2^2$. Apply Jensen to
$T_{c_1}$, then move it to the surface measures by Gaussian
reversibility. For any center the summed restricted surface
integrals against the translated Gaussian of variance $1-c_1^2$,
divided by $d$, are bounded by a constant. Indeed move each
slice out by $a v_j/d$, $3\le a\le4$. Its leaf becomes the unique
leader in $L_i$. In its block the advantage increases because all
have the same covariance with $i$ and distinct unit directions.
In other blocks the competitors gain only $O_B(d^{-3})$.
These tubes are disjoint, and the coordinate Jacobians
$1/\sqrt{1-c_{ij}^2}$ are bounded. For signed normal distances
from the Gaussian center at most $K'd$, the density on the tube
is at least a constant times that on the slice. For larger distances
use the full marginal density and $k\exp(-c'(K'd)^2)=o(1)$.
This proves the bound, then hypercontractivity on $T_{c_2}$
proves (H13). Reversibility here follows directly by integrating
the Gaussian transition density, including for surface measures.
Both orientations of a retained near transfer satisfy the restriction.

For $\|F\|_2\le1$ the part of $V$ above degree $h$ has cost in
(H13) tending uniformly to zero as $h\to\infty$ by factoring
$c$ through a slightly larger parameter. For fixed degrees (C15)
applies with right side $o(d^{-2a})\|F_n\|_2^2$ at each fixed
number $a\ge1$ of projected slots, for fixed $n$. Indeed the
normalized Frobenius norm of the tensor Gram has this bound by
(E12) at power $2a$, including the diagonal separately, and the
projection changes the off-diagonal entries by $O_B(d^{-4})$.
Consequently on compact heights the restriction differs from
the projection integrating out $v_j$ by $o(1)$ in the summed
$p$-norm of (H13), by the finite Hermite expansion as in (C14).
First take the averaged second norm and then interpolate
with (H13) at a slightly larger exponent. The projected terms
are individually bounded at that larger exponent by smoothing.
The compact slice densities are $O_B(1/k)$ in scaled units.

### Error of the ordered score

We give details at one pin and use the surface estimate at two.
For $x=T_i=d+u_i/d$, let $\widehat h_i^*=T_r C_i^*$,
$R_i^*=(\widehat h_i^*-h_i)/(s\sqrt A)$.
The following bounds hold on $|x|\le Kd$. For every finite $p$,
$(h_i+\widehat h_i^*)/s$ has conditional $p$-norm at most
$C e^{\beta u_i}$ by (R1), deleting just the block of $i$ and
using the outside survival bounds. For some $p>1/\beta$ and
$x\ge0$, we have on $t_i^\perp$
\[
 R_i^*=T_c F_i,\qquad
 \|F_i\|_p\le C e^{\beta u_i},\qquad
 \|F_i\|_p=o(1)\quad\text{for compact }u_i,                       \tag{H14}
\]
with a fixed $c<1$. Choose $b>r$ close enough that
$1/\beta<p<q'<1+1/b^2$, and $c=r/b$.
At fixed input height use **transverse** correlation $b$ in
place of $r$ in both scores, retaining the scalar conditional
$N(rx,\sigma^2)$ law. These modified scores give $F_i$ after
subtraction and normalization, by the semigroup identity.
In fact the integral defining $h_i$ uses survival given $Y_i\le y$,
an average over that scalar truncated above at $y$, independent
of the transverse input. Thus this factorization applies even
to the denominator in $h_i$.

First omit all siblings from that survival. In the notation
of EC (R2) the normalized derivative in interpolating the scalar
from the truncated value $U_0$ to $y=d+t/d$ is, up to sign,
\[
        \frac{y-U_0}{d}\sum_{a\in L_i} a_a D_a,\qquad
        a_a=z_{ia}/\sqrt A .
\]
Here $D_a$ is the conditional boundary density divided by $d$
with all other outside constraints imposed, at the interpolated
scalar $w_0$. The signed average of the coefficients tends to
zero by (H8)'s row sum estimate, and $\sum a_a^2\le k$.
We may keep $|y|,|U_0|\le K'd$, with the second cutoff sufficiently
larger than the first, and transverse input projections at most
$K''d$ in absolute value. The omitted costs are arbitrarily small
inverse powers by the Gaussian tails as in EC (R1)–(R2).
Each individual conditional density is bounded since its transverse
variance is at least $(1-b^2)(1-B^2/d^4)$. All normalizations
are at most polynomial.

For any subset $E\subset L_i$ the sum $\sum_{a\in E}D_a$ is at
most a constant times the conditional probability of a hit in $E$
on that box. Drop outside constraints and use the maximal-margin
partition of EC (E4) on the standardized residuals, whose hazards
are $O(d)$ and whose standard deviations are bounded below.
The hit probability is $T_b$ of an event of measure
$\le C_B e^{t_-}|E|/k$, by the weak marginal bound at $w_0$.
Its $q'$-norm is thus at most
$(C_B e^{t_-}|E|/k)^{1/(1+(q'-1)b^2)}$ by hypercontractivity.
Integrate this for $E=\{a:|a_a|>z\}$, using
$|E|/k\le\min(1,z^{-2})$. The exponent is strictly larger than
$1/2$. This gives a uniform $C e^{Ct_-}$ bound, with arbitrarily
small tail for large coefficient cutoff on compacts.
Arbitrary decay in $t_-$ holds in first moment by pinning a boundary,
dropping its block and using outside survival. Interpolation gives
arbitrary decay at $p$.

For the compact improvement, put $m_t=e^{-t}G(t)$. At bounded $t$
we have
\[
 E D_a=k^{-1}(m_t+o(1)+O_B(|z_{ia}|)).
\]
For $a,a'$ in different blocks,
\[
 E D_aD_{a'}\le k^{-2}
 (m_t^2+o(1)+O_B(|z_{ia}|+|z_{ia'}|+|z_{aa'}|)).
\]
The first formula follows by the scalar density and restoring the
boundary block as in (H8). The second uses two independent transverse
noise draws given the input, dropping both boundary blocks after
pinning. The two replicas have transverse correlation $b^2$.
The density estimate follows by the two-variable normal formula,
and the remaining survival limit by coupling the fixed scalars
back to random ones as in (H8). For pairs in the same block,
the expectation of the squared sum of the $D_a$ there is
$O_B(\nu^{2/(1+b^2)})$ by the subset bound at exponent two,
so the total tends to zero. Since $E(\sum D_a)^2\ge(E\sum D_a)^2$,
these upper estimates imply
$\sum_{a,a'}|E D_aD_{a'}-m_t^2/k^2|=o(1)$.
Thus the signed sum tends to zero in second norm, first with
bounded coefficients up to the mean of the truncated coefficients,
then without truncation by the integrable layer bound and
$k^{-1}\sum_{|a_a|>L}|a_a|\le1/L$. Interpolate to $p$.
Integrating the derivative against
$p_i(y)/(ds)\le C e^{-\alpha t+\beta u_i}$ gives (H14) for this part.

For the omitted siblings use the argument of EC following (R2)
on the **union**. At $y\ge0$ nonnegative siblings are bounded by
setting the scalar to $y$, giving a transverse smoothing of an
event of measure at most $\delta(t)$. For negative siblings
replace the truncated scalar by a standard normal conditioned
to be nonpositive, stochastically smaller for $x\ge0$, then
release the restriction at cost two. The resulting transverse
function before smoothing is between zero and one with mean at
most $M\bar\Phi(y)$. Thus the $q'$-norm before division by
$\sqrt A$ is at most $C e^{Ct_-} A^{1/(1+(q'-1)b^2)}$ by (H5)
and hypercontractivity (below $d/2$ enlarge $C$). Interpolate
with arbitrary survival decay in all finite norms from (R1),
keeping an exponent above $1/2$. This completes (H14).

### Integration of the transfer estimates

We supply the details of how the changes affect EC (R3)–(R5).
First, (R1) gives bounded $p_0$-moment of $\max_i h_i/s$ for
$2<p_0<1/\beta$. Use the one-pin estimate with exponent $p_0$
above $d$, exponent greater than $1/\beta$ below $d$, and
integrate against $\lambda$. Thus $J=o(1)$ by vanishing
disagreement. Likewise (H14) gives bounded $p_0$-moment for the
maximum of $|R_i^*|$ over nonnegative input heights.
Outside the box use Gaussian tails, enlarging $K$.
For negative heights (R1) at high orders bounds the maximum of
$(h_i+\widehat h_i^*)/s$ there by $k^{-\beta}$ except with
arbitrarily small inverse polynomial probability as in EC.
On retained inputs the slope is at least $k^{-\beta/2}$ with
arbitrarily small prescribed inverse polynomial exception,
choosing (H12)'s $q$ sufficiently large.

For far transfers $v>1$ on retained inputs, Hölder gives mass
$O(J^{1-\xi})$ for a fixed sufficiently small $\xi>0$. Their
error paired with $\widehat h^*-h$, divided by $s$, is $o(J+A)$
by the preceding maximum bounds, choosing
$(1-\xi)(1-1/p_0)>1/2$. Negative heights cost $o(J)+o(A)$ by
the slope. On discarded near transfers and discarded inputs
the same estimate follows from mass $O(A^\theta)$ with
$\theta(1-1/p_0)>1/2$ for the nonnegative heights. For negative
heights on discarded inputs use their $O(A)$ mass directly.
Negative heights on near transfers imply a superpolynomially
low maximum. By the equivariant small-set estimate of EC (R4)
these discarded and far transfers, as signed vectors after
$T_{\sqrt r}$, have norm $o(\sqrt{s(A+J)})$, taking
$\theta,1-\xi>1/(2\alpha)$. All restrictions are equivariant
for the full tree. For a smaller transitive group preserving the
covariance, the blocks too are invariant as a system, since they
are the connected components of $|z|>B$ (all edges across root
children occur). Hence the estimate still applies.

On retained near transfers apply TC (C18) at fixed $u$, aggregating
the measure over ordered pairs **before** estimating the positive
excess. Explicitly this measure at $v$ is the sum of the two-pin
densities in scaled units times the conditional laws restricted to
the transfer conditions, without weights $f_j$. Its mass on a
given value of $b$ in (H12) is bounded by
\[
  C_{B,N,q} e^{-2u-u^2/d^2}\exp(-N u_- - qb/4)
\]
on $|x|\le Kd$, by the weak density bound, deletion of both blocks
and (H12), taking a geometric mean. Use $b=0$ separately with
the same bound. For a test with $p$-norm at most $M_p$ on these
measures, mass at most $P$ and slope at least $h$, the integral
of its positive excess over $\Lambda h v$, multiplied by $\Lambda$,
is at most $C_p M_p^2 P^{1-2/p}/h$. This follows by the two bounds
in (C18), and only requires uniform bounds at each $v$, not a
norm of a supremum.

For $|R_I^*|+|R_j^*|$ use (H14) and the first, Jensen step of
(H13) with $\|F_i\|_p$ on the right, which works at any finite
$p$ without the second smoothing. Including the first marginal
density gives
\[
                   M_p^p\le C e^{-u-u^2/(2d^2)+p\beta u}
\]
with compact improvement to $o(1)$, for both orientations.
Here a change of height by $1/d$ costs a bounded factor.
For the test (C16) with $c=\sqrt r$, use its scalar factorization
and (H13) at some $p>2$ to obtain
\[
                M_p^p\le C e^{-u-u^2/(2d^2)+p\beta(x^2-d^2)/2}.
\]
Thus on positive heights the exponent after (C18) is at most
$-(1-2\beta)(u+u^2/(2d^2))$ up to an additive constant.
Negative heights and the sum over $b$ are absorbed by the mass
factor, choosing $N,q$ large. As in EC one uses the universal
slope for $b>d^2$ or $u_->d^2/2$, increasing these fixed exponents
enough to absorb polynomial costs. For $x<1/d$ inside the box
the crude polynomial residual bound suffices by the same estimate.
Outside the box the individual (C14) bound and universal slope
apply as in TC since $\beta+\gamma<1$ there for the exponent
$\gamma<1/2$ of that estimate. These arguments use only finitely
many required moments, so a single fixed $q$ suffices.

Optimization of (C18) as in TC now gives
\[
 |E\langle f-C,\widehat h^*-h\rangle|/s=o(J+A).
\]
Replacing $\widehat h^*$ by $T_r C$ costs
$o(\sqrt{AQ/s})$ as in (R4) by (E5) with our block deletion.

### The fitted moment and the quadratic recovery

In EC (R6) the same integration by parts on $C_i^*$ gives
\[
 \left(k^{-1}\sum_{j\ne i}
 |1_{\{j\in L_i\}} L^*_{ij}-L^0|^2\right)^{1/2}=O_B(\sqrt A).
\]
Indeed omitted coefficients cost $O(\sqrt\nu)$, the density
variation costs $O_B(l)$, and (H8) gives the survival comparison.
Restoring the second pin's block costs $O_B((\Delta+\nu)^{3/4})$
by (H5) and survival decay as in (H7). The common coefficient
uses the actual unconditioned survival. Multiply the error by
$d\sqrt{\|R\|_{\rm op}/k}=o(1)$ as in EC. Restoring $C_i$
by the one-pin estimate (H5) with outside survival and Hölder
as after (R6) costs $o(ds\sqrt A/k)$ in the transverse moment.
Thus the fit stationarity conclusion after (R6) holds unchanged.

For completeness take the test of (C16) with
$\psi_i=T_{\sqrt r}(f_i-C_i)/\sqrt Q$ on subsequences with
$Q/s\gtrsim J+A$. Its scalar factorization (C17) and the compact
projection result following (H13) replace the test at
$v=a/\Lambda$ by $e^{\beta u}B_{ij}^0$ with vanishing error in the
aggregated second norm for fixed $a>0$, $\Lambda\to\infty$.
Indeed the first height varies by $O(1/d)$ from $d$ on compacts,
and the normalized input of the transverse smoothing is Lipschitz
in that height in second norm as in (C16). For the projected terms
use contractivity. The summed $p$-norm bounds above permit
truncation of large $a$ by integrating $C a^{1-p}$ for bounded
$b,u$, then removing the other cutoffs by (C18).
The first Hermite terms agree after projection up to $o(1)$ by
the preceding moment estimate and the regression identity in TC's
conclusion. The constants agree, and the remaining parts have
second norm at most $r$. Reversal and summing squared differences
over all pairs, then dropping within-block terms, give
\[
              k^{-2}\sum_{i,j:\,j\in L_i} E[(B_{ij}^0)_+^2]
                   \le r^2+o(1).
\]
For an upper bound after projection one can drop all restrictions
except survival of the other blocks, using (C11) in probability
on the original near transfers. The one- and two-copy survival
limits after the two pins follow by the coupling in (H8).
Consequently the replacement of this indicator by $G(u)$ follows
exactly as in TC's conclusion, by vanishing of every fixed positive
Hermite degree and the bounded gradient energy of the projected
positive part. The summed density factor tends in average to
$e^{-2u}$ since $l\to0$. Integrating as in (R5), the limsup of
$\Lambda$ times the retained positive excess is bounded by
$\Gamma(2-\beta)r^2/(2\beta)=G_0r/2$. Taking
$\Lambda=\sqrt{r/(2J)}$ gives
\[
                         Q/s\le 2rJ+o(A+J).
\]
If $J=0$ strict ordering already gives $f=C$. The bound also holds
along subsequences with $Q/s=o(A+J)$. Expanding $S(f)$ about $C$
and inserting the ordered score and the linear deficit proves (H2).

## Reading the deficit at two levels

Let $n,m\to\infty$ and use the independent-block parameter $t$
and the window coordinate $h$ of [GW1–GW2](GREM_WINDOW.md).
Writing $R'$ for the independent-block covariance with row sum
$L=1+(m-1)t$, the normalized matrix is
\[
 R=\frac{k-1}{k-L}(R'-L\mathbf1\mathbf1^\top/k)
                 +\mathbf1\mathbf1^\top/k .
\]
Conversely, for the two within- and between-block entries $a,b$
of a normalized matrix, $t=(a-b)/(1-b)$ gives this representation
when $a>b$. The same covariance identity holds for
$-1/(m-1)\le t\le0$, using independent equicorrelated blocks.
A coincident block cannot occur on a saturating sequence.
For bounded $d^2|t|$, (C1) gives a linear relative loss comparable
to $\eta^2\asymp d^4t^2/n$ (zero at $t=0$), and (C9) gives the
corresponding positive cost for fits on saturating sequences.
For negative unbounded scaled parameter one necessarily has
$m=O(d^2)$ and EC applies.

For $t>0$, $h\to+\infty$ and $d^2t\to\infty$, put
\[
 D_t(u)=\Pr\{\max_{j<m} X_j >
     \sqrt{1-t}(d+u/d)+\sqrt t\, Z\},
\]
using independent standard normals. Then
\[
         1-S(C)/s=2\int_{\mathbb R}g(u)G(u)D_t(u)\,du
                         +o(D_t(0))\asymp_r D_t(0).               \tag{H15}
\]
Indeed $D_t(0)\to0$ by GW1 and $1/n=o(D_t(0))$ by the binomial
calculation of (H3) with the actual $t$, valid also for small
$m$. Work directly with the independent blocks. In (H10) the
reverse bound up to the same error follows because the excess
over the union of two hit sets differs from the sum of their
excesses by at most the distinct-hit indicator plus the excess
of leaves hitting **both**. The latter is at most the number of
first-column high leaves with a higher sibling and with their
own second column high. Conditional on the first height, the
sibling event and the second height are independent. After division
by $\nu$ its expectation is bounded by
\[
 \int_u^\infty \lambda(z)D_t(z)
            \bar\Phi((y-r(d+z/d))/\sigma)\,dz=o(D_t(0))
\]
on compacts by (H5) and dominated convergence, with the same
integrable domination after multiplying by remaining survival.
In (H9) outside survival is independent of the sibling events,
so both directions follow by (H5) and hypercontractivity, including
the tails. This proves (H15) by (H11), with upper bound by (H5)
and lower bound on $[-1,0]$. The separation used in (H5) follows
from $d^2(1-t)\to\infty$ here.

For a nonlinear rule the parameter refers to a fit. If
$S(f)/s\to1$, the normalized maximum must have standard Gumbel
limit. Also $d^2 t/n\to0$ by the normalized between-block entries.
Thus changing to the independent-block maximum moves the scaled
height by $o_P(1)$ (its common mean has variance $L/k$).
At finite $h\to H$ the maximum limit instead has intensity
$\Phi(H)<1$ by GW1. At $h\to-\infty$ the expected number of
blocks exceeding $d$ tends to zero by comparison with arbitrary fixed negative $H$ in GW1. Indeed
the block maximum tail is nonincreasing in $t$ by Gaussian rectangle
differentiation, since every off-diagonal entry increases. Consequently **for each fixed upper bound on $h$ there is a
uniform positive relative deficit for rules with such a fit**,
by the same subsequence argument and TC's leading upper bound.
This assertion is qualitative in the size of the constant.
The explicit ratios (G1)–(G2) concern the linear winners.

Below the window, if $d^2t\to\infty$ on a saturating fit sequence,
the normalized within-block entry is $a=t+O(t/n)$ and the
between-block entry is $O(t/n)$. Thus the inside entry diverges
in scaled units and all outside entries are bounded there.
In (H3) one can use the equicorrelation $a$ directly, so (H2)
applies even for subpolynomial $m\to\infty$. Moreover
$\Delta\asymp D_t(0)$. To see this, conditional sibling competition
at a pin for within-block entry $a$ is the same as for independent
blocks at parameter $a$, by restriction to the one block.
Alternatively compare (H2) for the normalized winner to (H15)
for one direction. For the other, since $a\le t$ and
$d^2(t-a)=O(d^2t/n)=o(1)$, compare
$\sqrt{1-t}\,d+\sqrt t Z$ and $\sqrt{1-a}\,d+\sqrt a Z$
in the definition of $D_t$. A uniform comparison is given below.

For a direct estimate one only needs
$|Z|\le C(1+d\sqrt t)$ for typical tilted draws, as follows.
Let $F(z)=1-\Phi(\sqrt{1-t}\,d+\sqrt t z)^{m-1}$.
Its negative logarithmic derivative on $z\le0$ is at most
$C\sqrt t(1+d)$ by the normal hazard bound and concavity of
$1-(1-p)^{m-1}$ in $p$. Hence
$E[F(Z)1_{\{|Z|>C'(1+d\sqrt t)\}}]\le F(0)/4$ for a large
absolute $C'$, by the Gaussian tail. Since $E F\ge F(0)/2$
the retained part pays at least half the expectation. On that
interval the change of threshold times $d$ is
$O((d^2t/\sqrt{1-t}+d\sqrt t+d^2t)/n)=o(1)$.
For $t>1/2$ use $n\ge k^{1/3}$ eventually by the window location
and $d\sqrt{1-t}\to\infty$. The same hazard bound now gives
$\Delta\gtrsim D_t(0)$, as required. Thus the nonlinear loss is
at least a fixed positive multiple of $D_t(0)$ on these sequences.

This is an internal written proof using the preprint inputs of
TC and EC and the stated maximum comparison. The count threshold
is ineffective. No independent review, formal verification or
numerical computation is claimed.
