# Complementary Gaussian exchanges require a finite change

Fix \(0<r<1\). Let \(A\) be an ordinary balanced planar partition
satisfying the exact priced winner equations at \(r\), and let \(T\)
be the centered regular simplex. Neither a Hessian hypothesis nor
global optimality of \(A\) is assumed. The complementary independent
copy exchange of (SX5) strictly decreases the sum of the two
stabilities whenever the exchange changes a positive sufficiently
small Gaussian mass. This holds for arbitrary measurable swap
regions, including unbounded regions.

Moreover the threshold for swap mass is uniform over all actual
maximizers \(A\) on a compact interior positive-correlation band.
Thus a profitable exchange of these two sources requires a
finite-amplitude change. In particular, increasing the degree of the
price-optimized approximate-score exchange until its scores converge
to the original full winner scores cannot ultimately give a gain.

## Normal margin of the simplex

Orient a pair \(i,j\) so the point \(z\in T_j\) has inward normal
coordinate \(t\ge0\), and let \(s\) be its tangential coordinate along
the simplex ray. Then \(s\ge-t/\sqrt3\). Write
\(q=r/\sqrt{1-r^2}\), \(v=qt\), and \(w=qs\).
By the conditional score formula (CT2), its active \(j,i\) margin is
\[
 G_{ji}(z)=\int_0^\infty
           [\phi(u-v)-\phi(u+v)]\Phi(w+u/\sqrt3)\,du .
\]
When \(0\le v\le1\), use \(w\ge-1/\sqrt3\) and
\(2\Phi(v)-1\ge 2v\phi(1)\). When \(v\ge1\), retain \(u\ge v\),
where the last normal CDF is at least \(1/2\), and use
\(\int_v^\infty[\phi(u-v)-\phi(u+v)]du
=1/2-\Phi(-2v)\). Both estimates give
\[
 G_{ji}(z)\ge c_r\min(t,1),\qquad
 c_r=\min(q,1)\min\{2\phi(1)\Phi(-1/\sqrt3),\
                            (1/2-\Phi(-2))/2\}>0 .           \tag{FX1}
\]
In particular the simplex sublevel measure of a pair margin
is at most \(C_r u\) for \(u>0\), directly by the one-dimensional
normal-coordinate density for \(u<c_r\) and by total mass for
\(u\ge c_r\).

## The global small-exchange estimate

Take independent Gaussian inputs \(x,z\), with label difference
\(D=1_A(x)-1_T(z)\). Let \(B\) be the measurable swap region.
Remove its part where \(D=0\), which has no effect. Set
\(B_{ij}=B\cap(A_i\times T_j)\) for \(i\ne j\). Exact balance
is equivalent to \(\int_B D\,d\gamma_4=0\).
For \(x\in A_i\), write its nonnegative active \(i,j\) margin as
\[
 M_{ij}(x)=(T_r1_{A_i}-T_r1_{A_j})(x)-(\beta_i-\beta_j).
\]
Its zero set within \(A_i\) is Gaussian null. Indeed the pair
score is real analytic. If it were constant everywhere, balance
and Mehler injectivity would contradict the positive disjoint
cell volumes. Define
\[
 R=\sum_{i\ne j}\int_{B_{ij}}
                          (M_{ij}(x)+G_{ji}(z))\,d\gamma_4 .
\]
Then \(R>0\) for any swap of positive mass. After subtracting the
price term by exact balance, expansion of (SX5) with
\(h=1-2\,1_B\) gives the exact combined stability gain
\[
           2\bigl[Q_r(1_BD)-R\bigr].                         \tag{FX2}
\]

Write \(\theta=(1-r)/(1+r)\) and
\[
 \sigma_A(\eta)
       =\max_{i\ne j}\gamma_2(A_i\cap\{M_{ij}\le\eta\}).
\]
Then \(\sigma_A(\eta)\to0\) as \(\eta\downarrow0\).
On \(B_{ij}\cap\{t>1\}\), (FX1) bounds its mass by \(R/c_r\).
Gaussian hypercontractivity therefore bounds the squared
smoothed norm of that indicator by \((R/c_r)^{1+\theta}\).

For \(B_{ij}\cap\{0\le t\le1\}\), let
\(g(x,s)=\int_{0}^{1}1_{B_{ij}}(x,s,t)d\gamma_1(t)\).
By packing a density bounded by \(\phi(0)\) at the origin,
the first moment in \(t\) of each section is at least
\(g(x,s)^2/(2\phi(0))\). Thus (FX1) and the candidate margin
give
\[
 \|g\|_2^2\le C R,\qquad
 \int M_{ij}(x)g(x,s)\,d\gamma_3(x,s)\le R,\qquad
 C=\frac{2\phi(0)}{c_r}.
\]
The product Mehler kernel has bounded normal factor on \([0,1]^2\),
for example by \(K=(1-r^2)^{-1/2}\exp(r/(1-r^2))\).
By positivity and Fubini, the squared smoothed norm of
\(1_{B_{ij}\cap\{0\le t\le1\}}\) is bounded by
\(K\|T_{\sqrt r}g\|_2^2\), using the remaining three
Gaussian coordinates \(x,s\).

Split \(g=g_0+g_1\) at \(M_{ij}\le\eta\).
Gaussian hypercontractivity with \(p=1+r\) gives
\[
 \begin{split}
 \|T_{\sqrt r}g_0\|_2^2
  &\le \|g_0\|_p^2
   \le C R\,\sigma_A(\eta)^\theta,\\
 \|T_{\sqrt r}g_1\|_2^2
  &\le \|g_1\|_p^2
   \le \|g_1\|_1^{2\theta}\|g_1\|_2^{2(1-\theta)}
   \le C^{1-\theta}R(R/\eta^2)^\theta .
 \end{split}
\]
The second line uses \(\|g_1\|_1\le R/\eta\).
Combining the two terms, then summing the six oriented label
pairs and two normal ranges using Cauchy–Schwarz and
\(|D|^2=2\), gives the explicit bound
\[
 \frac{Q_r(1_BD)}{R}
 \le144\left[
  2K\{C\,\sigma_A(\eta)^\theta+
                 C^{1-\theta}(R/\eta^2)^\theta\}
                       +c_r^{-1-\theta}R^\theta\right].     \tag{FX3}
\]
Choosing \(\eta=R^{1/4}\) makes the right side tend to zero.
Also \(R\le 3\gamma_4(B)\), since the score gaps and price
differences are bounded by one. This proves strict local
loss by (FX2), with no support restriction.

For actual maximizers with rates in a compact interior band,
the decay \(\sup_{A,r}\sigma_A(\eta)\to0\) is uniform.
Otherwise take a strongly convergent subsequence of maximizing
partitions in their active planes and a convergent subsequence
of the centered prices, which have bounded differences.
Scores converge uniformly on compact sets by Mehler smoothing.
The limiting prices make the limit partition a winner, and the
limit is an actual maximizer. A positive limiting measure at
vanishing pair margin would then give a positive-measure
zero set of that limiting pair score. This is ruled out by the
analytic nonconstant argument above. Explicit constants in
(FX3) vary uniformly on that compact correlation band.

## Consequence for increasing score truncations

Let \(S_N(x,z)=D\cdot T_r\Pi_{\le N}D\), the score used in (SX6),
and let \(p_N\) be any price minimizing
\(\mathbb E[-S_N+p_N\cdot D]_+\). Ties may be purified as in
(SX6). The same argument applies when only the candidate score
is truncated and the full simplex score is retained. More
generally suppose \(S_N\to S=D\cdot T_rD\) in \(L^1\).

At the true candidate prices and with zero simplex prices, the
full priced \(S\) is nonnegative. It follows that the minimized
objective tends to zero. The price sequence in the centered
label plane is bounded, because
\(\mathbb E|p\cdot D|=\tfrac19\sum_{i,j}|p_i-p_j|\) and
\(\mathbb E D=0\). Thus on any convergent subsequence of prices,
the limiting full priced score is nonnegative almost everywhere.
It has zero level set of measure zero on the unequal-label
region. For this, condition on \(x\in A_i\) and on the assigned
auxiliary label \(j\ne i\), and use the analytic nonconstant
simplex pair score as a function of \(z\). Hence the negative
or tie region of the approximating priced score tends to zero
in measure there. Any changes chosen on ties obey the same
bound. Every resulting swap either is trivial or strictly
loses for all sufficiently large \(N\), by (FX3).
This conclusion concerns the movements selected by convergence
to the original winner scores. It does not rule out a finite
exchange selected by genuinely different probes.
