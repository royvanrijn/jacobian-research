# One angular comparison across radii and correlations

Let \(F\) be the indicator vector of a measurable three-colouring of
the Gaussian plane. Write \(p(R)\) for its three fractions on the
circle of physical radius \(R\), in turns, and
\(d\mu(R)=R e^{-R^2/2}\,dR\). Balance means \(\int p\,d\mu=b=\mathbf1/3\).
For \(0<r<1\) let \(P_r\) be Gaussian conditional expectation at
correlation \(r\), \(S_r(F)=\langle F,P_r F\rangle\), and
\(N_r=1-S_r(T)\) for the regular tripod \(T\). With \(C(p)\) the
three separately centred arcs at each radius put
\[
 X_r(p)=S_r(C(p))-S_r(T),\qquad L_r(F)=S_r(C(p))-S_r(F).
\]
The three indicators in \(C(p)\) need not form a partition.
For balanced colourings the desired strict sign is \(L_r(F)>X_r(p)\) away from tripods.

* WAP1 tests all radii and noise levels with one signed integral.
  For example, at a worst ratio with \(.961\le r\le s\le .97\),
  necessarily \(X_s(p)\le 2X_r(p)+6\cdot10^{-11}\). The refined
  obstruction violates this by a factor above 57 at \(r=.9613,\ s=.97\).
* WAP2–WAP3 transfer a comparison to other widths by integrating
  cumulative mass differences against a single price variation.
  One genuine replacement works at a continuum of correlations.
  At a maximizer a quadratic estimate can be used in the same bound.
* WAP4–WAP5 give a strict comparison on whole cones around the two
  adverse profiles on \([.95,.97]\), down to arbitrarily small
  amplitudes. Both transverse label changes and unrestricted
  oscillations with sufficiently small cumulative error are allowed.

These are partial results in the [unresolved interval](THREE_CELL_COVERAGE.md).
The global sign is open. In particular WAP1 gives necessary conditions
on an arbitrary worst ratio, without proving that every profile violates them.

## WAP1. Testing the whole curve of independently centred gains

For a balanced \(F\), a worst ratio means that for some \(0<\alpha\le1\),
\(1-S_r(F)=\alpha N_r\) and \(1-S_s(A)\ge\alpha N_s\) for every
balanced partition \(A\) and every \(0<s<1\).
See [RR8–RR9](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
for the reduction to such a planar witness. Thus with \(\delta=1-\alpha\)
\[
 L_s\ge X_s-\delta N_s,\quad
 L_r=X_r-\delta N_r,\quad L'_r=X'_r-\delta N'_r .              \tag{1}
\]
Primes denote correlation derivatives with the colouring fixed.

Use \(z=\cos(\theta)\) for relative radian angle and \(d_s=1-s^2\).
In the product of the radial marginals and uniform angles the
Gaussian density and its angular derivative are
\[
 K_s(R,S,z)=d_s^{-1}\exp\left(
  \frac{sRSz-s^2(R^2+S^2)/2}{d_s}\right),\qquad
 D_s=\partial_z K_s=sRS K_s/d_s .
\]
Let \(\Delta(R,S,z)\) be the agreement of the independent arcs
minus that of \(F\), integrated with uniform angles over
\(\cos(\theta)\ge z\). It is nonnegative by circular rearrangement
for each label, applying [Christ and Iliopoulou, Theorem 1.1](https://arxiv.org/abs/1808.08368)
to a set, a reflected set and a centred arc on the circle. Also
\(\Delta\le U(z)=\arccos(z)/\pi\), since the sum of the three
aligned overlaps at any shift is at most \(\sum p_i(R)=1\).
The full-circle difference vanishes. Layer integration gives
\[
 L_s=\int D_s\Delta\,d\Lambda,\qquad
 d\Lambda=d\mu(R)d\mu(S)dz,\quad -1<z<1 .
\]
In particular the **same** \(\Delta\) occurs everywhere. This
uses the mechanism of [PD4](THREE_CELL_DILATION_PAIR_DISPLACEMENT.md)
and [UA2](THREE_CELL_UPPER_ANCHOR_DILATION.md) with the actual widths
in place of the cyclic projection.

Let \(\eta\) be any finite positive measure compactly supported in
\((0,1)\). Choose real \(B,C\) with
\(B N_r+C N'_r\ge\int N_s\,d\eta(s)\), and put
\[
 W=B D_r+C\,\partial_rD_r-\int D_s\,d\eta(s).
\]
Choose an integrable radial kernel \(J(R,S)\) with a lower bound
\(\int J\Delta\,d\Lambda\ge\Gamma_J(p)\) as below. Then
\[
 \boxed{\quad B X_r+C X'_r-\int X_s\,d\eta(s)
 \ \ge\ \Gamma_J(p)-\int (J-W)_+ U\,d\Lambda .\quad}          \tag{2}
\]
Indeed (1) bounds the left side below by \(\int W\Delta\).
Subtract \(J\) there and use \(0\le\Delta\le U\).
All differentiations and interchanges here are justified on compact
correlation bands by a polynomial times a decaying Gaussian in the
two radii after including the marginal densities.

**Shared radial tests.** One can take \(J=0\). More generally take
\(J(R,S)=\int f_a(R)f_a(S)\,d\tau(a)\) with bounded real measurable
probes on a finite measure space, jointly measurable and uniformly
bounded. Put \(A_i(R)=\sin(\pi p_i(R))/\pi\). For planar vector
triples \(v\) define
\[
 h_p(v)=\min_{y\in\mathbb R^2}\sum_i A_i|v_i-y|.
\]
A valid choice is
\[
 \Gamma_J=
 \int\sum_i\left(\int f_a A_i\,d\mu\right)^2d\tau(a)
 -\left(\sup_{\int\sum_i|v_{a,i}|^2d\tau\le1}
 \int h_{p(R)}\left(\int f_a(R)v_a\,d\tau(a)\right)d\mu(R)\right)^2. \tag{3}
\]
Indeed integrating \(\Delta\) in \(z\) tests the cosine since the
constant cancels. Its value is
\(\sum_i(A_i(R)A_i(S)-u_i(R)\cdot u_i(S))\) for the actual first
moments \(u_i=\int_{F_i}(\cos\theta,\sin\theta)d\theta/(2\pi)\).
They close and \(|u_i|\le A_i\) by choosing the largest cosines.
Dualize the norm of the array \(\int f_a u_i\,d\mu\), then subtract
one common vector \(y(R)\) before applying the caps. This proves
(3). The support is sharp by the measurable arc construction of
[GAC2](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac2-exact-global-rank-one-moment-loss)
applied to the summed field. Maximizing separately for each \(a\)
can lose this constraint. The positive-part term in (2) accounts
for any overlap of this test with the noise weights.

**A consequence requiring no angular optimization.** For
\(.961\le r\le s\le .97\) take \(B=1,\ C=0,\ J=0\) and mass \(1/2\)
at \(s\). The condition on \(N\) follows from the positive Hermite
expansion of stability. For the correlated pair \(X,Y\) set
\[
 x=\frac{|X+Y|^2}{4(1+r)},\qquad y=\frac{|X-Y|^2}{4(1-r)}.
\]
These are independent unit exponentials. Direct division gives
\[
 D_s/D_r=(s/r)(d_r/d_s)^2
 \exp\left(\frac{s-r}{1+s}x-\frac{s-r}{1-s}y\right)
 \le 1.7 e^{.0046x}.
\]
Thus \(D_s/2\le D_r\) through \(x=25\). Relative to the true
pair law the density of \(D_r U\,d\Lambda\) is
\((rRS/d_r)\theta\sin\theta\) with \(\theta=\arccos z\).
This is at most \(4ry/(1+r)\le2y\) by
\(\theta\sin\theta\le2(1-\cos\theta)\). The error in (2) is at most
\(1.7e^{-.9954\cdot25}/.9954<3\cdot10^{-11}\). Consequently
\[
                 X_s\le 2X_r+6\cdot10^{-11}.                  \tag{4}
\]
This test uses no floors, regularity or prescribed direction of the
widths. It excludes a steep rise of the aligned gain anywhere in
this band. It cannot alone exclude a slowly varying positive gain.

**A relative test on the entire unresolved interval.** There is
also a differential version with no additive error at zero gain.
Write \(X=X_r(p)\ge0\), \(k_0=1/r+4r/d_r\),
\(m=r(1-r)^2/(1+r)\), and \(a=\min(X,m)\). Then
\[
 X'_r(p)\le k_0 X+\frac{a}{1+r}\big(1+\log(m/a)\big),          \tag{4a}
\]
with the last term zero at \(a=0\).
Indeed the logarithmic derivative of \(D_r\) is
\(k_0+Z/(1+r)\), where \(Z=x-(1+r)y/(1-r)\).
For \(t\ge0\), the mass of \(Z>t\) under \(D_r\Delta\,d\Lambda\)
is at most both \(X\), by (1), and
\[
 \frac{4r}{1+r}\int_0^\infty y e^{-y-t-(1+r)y/(1-r)}dy=m e^{-t}
\]
by the preceding density bound. Integrate the lesser bound in
\(t\), discard the negative part of \(Z\), and use
\(X'_r=L'_r+\delta N'_r\le L'_r\). This proves (4a).
Neither (4) nor (4a) implies that a fixed partition attaining the
worst ratio at one rate attains it at any other rate.

## WAP2. Changing widths once for a continuum of noise levels

For zero-sum triples use \(|z|_{\rm TV}=\sum_i|z_i|/2\), dual to
oscillation. Let \(q\) be any balanced reference width function of
locally bounded variation on \(0<R<\infty\), and set
\[
 P_{p,u}(R)=\int_0^R(p-u)\,d\mu,\qquad
 {\cal D}_q(p,u)=\int |P_{p,u}|_{\rm TV}
                      (dR+\pi R\,|dq|_{\rm TV}).
\]
Here \(|dq|_{\rm TV}=\sum_i|dq_i|/2\) is the variation measure.
In particular a constant interval split into smaller intervals has
exactly the same cost. Put \(c_s=\sqrt{2/\pi}\,s/\sqrt{1-s^2}\).
On any compact \(K\subset(0,1)\) there exists **one ordinary**
colouring \(G\) of widths \(q\) for which at every \(s\in K\)
\[
 S_s(G)\ge S_s(F)-4c_s{\cal D}_q(p,q)
                     +\|P_{\sqrt s}(F-G)\|_2^2 .              \tag{5}
\]
The rightmost term always dominates
\(\|P_{\sqrt s}(p-q)\|_2^2\), using radial extension to the plane,
since circular averaging commutes with \(P_s\). We assume balance
of \(F\) throughout. Infinite right-hand costs need no proof.

### Angular assignment prices

For continuous scores \(U_i\) on a circle and quotas \(q\), the
maximum average score among assignments of these quotas equals
\[
 h_U(q)=\min_\lambda\{H_U(\lambda)+\lambda\cdot q\},\qquad
 H_U(\lambda)=\int\max_i(U_i-\lambda_i)\,d\sigma .             \tag{6}
\]
Here \(d\sigma\) is angular probability. Restrict first to positive
quotas. With minimum price zero the objective is coercive. At a
minimum, \(q\) belongs to the compact convex set of masses obtained
by splitting each tie region among its winners. Otherwise a separating
vector gives a negative one-sided derivative of the objective
(the derivative of the maximum takes the largest directional
derivative on the tie). The same masses are realized by cutting the
finitely many tie regions in angular order. This proves equality.
For each absent label set its price to the maximum of its score
minus the winning envelope of the active labels. Every label then
touches the envelope, possibly only at one point.

Suppose each pair contrast is \(c\)-Lipschitz in physical distance
on the plane, with \(c>0\). At radii \(R,S\) order the differences
\(\lambda_i(R)-\lambda_i(S)\) decreasingly. For the first one or
two indices \(I\) let \(g\) be the adjacent gap in this ordering.
Let \(m_R\) be the maximum adjusted score inside \(I\) minus the
maximum outside at \(R\), and similarly at \(S\). Comparing at the
same angle gives
\[
 m_R\le m_S-\epsilon,\qquad \epsilon=g-c|R-S|.
\]
This follows by taking the maximizing index inside at \(R\) and
outside at \(S\). If \(\epsilon>0\), \(m_S\) reaches both \(0\)
and \(\epsilon\) by touching at the two radii and connectedness.
Its Lipschitz bound in turns is \(2\pi Sc\) by the same contrast
argument. The two paths between these values give
\(\sigma(0<m_S<\epsilon)\ge\epsilon/(\pi Sc)\).
Every point assigned inside at \(R\) is strictly inside at \(S\),
and this extra open strip is also assigned inside at \(S\) only.
The analogous strip \(-\epsilon<m_R<0\) gives the other denominator.
Thus
\[
 g\le c|R-S|+\pi c\min(R,S)[q_S(I)-q_R(I)]_+ .
\]
This also proves uniqueness of the touching prices modulo constants
by comparing two choices at one radius. Summing the two gaps gives
\[
 \operatorname{osc}(\lambda(R)-\lambda(S))
 \le 2c\left(|R-S|+\pi\min(R,S)|q(R)-q(S)|_{\rm TV}\right).    \tag{7}
\]
For measurability, normalize prices to sum zero. They depend
continuously on scores in uniform norm and quotas in the closed
simplex. Indeed all differences are bounded by the maximum absolute
contrast by touching. Every subsequential limit minimizes (6) and
still touches, hence is the unique choice. The tie allocations can
be chosen measurably by solving their finite linear constraints
(enumerate feasible basic solutions in fixed order), then using
cumulative angular measure to split each region.

With right-continuous representatives, (7) gives the measure bound
\(|d\lambda|_{\rm osc}\le2c(dR+\pi R|dq|_{\rm TV})\) by partitions
of intervals. Where a smaller constant applies on every compact
subannulus this bound improves locally. Integration by parts yields
\[
 \int\lambda\cdot(p-u)d\mu\le 2c{\cal D}_q(p,u)                 \tag{8}
\]
for any balanced profile \(u\). The boundary terms vanish by balance,
since \(P_{p,u}=O(R^2)\) at zero and \(O(e^{-R^2/2})\) at infinity
and the prices grow at most linearly. This is the only radial
integration by parts needed.

### Keeping one replacement

The contrasts of \(U=P_s F/c_s\) have Lipschitz constant at most
one. Indeed the directional derivative of a contrast before division
is
\[
 \frac{s}{\sqrt{1-s^2}}\mathbb E[(e\cdot Z)
                  (F_i-F_j)(sx+\sqrt{1-s^2}Z)]
\]
for a unit vector \(e\) and standard planar Gaussian \(Z\).
The bound is strict on each compact spatial disk uniformly on \(K\)
by continuity and positive mass of the third label. These bounds
persist for every convex mixture of the normalized scores.

For each mixture \(U\), (6) and (8) show
\(\sup_{G:q}\langle G-F,U\rangle\ge-2{\cal D}_q(p,q)\).
If the cost is positive there is uniform positive slack in this
inequality. Use a compact interior annulus carrying positive cost
and the smaller Lipschitz constant there in (7)–(8). If the cost
is zero take \(G=F\), since the continuous primitive vanishes.

To obtain all inequalities together, first allow fractional \(G\)
in the simplex with angular means \(q\). These form a weakly compact
convex subset of \(L^2(\gamma_2)^3\) by boundedness and weak closure.
For any finite list of scores the attainable payoff vectors meet
the orthant above the common lower bound with half the slack.
Otherwise strict separation gives a nonnegative vector of coefficients,
hence after normalization a contradicting mixture. Compactness gives
a single fractional solution for every \(s\in K\). Divide the circle
into arcs of length at most \(\epsilon\) turns. On each arc at each
radius assign consecutive pieces of lengths equal to the three
fractional masses there. The quotas persist and the normalized
payoffs change uniformly by at most \(2\pi\epsilon\int R\,d\mu\),
by subtracting the scores at one endpoint and using the contrast
bound. Choose \(\epsilon\) to absorb this in the slack.
Finally use the exact quadratic expansion
\[
 S_s(G)=S_s(F)+2\langle G-F,P_s F\rangle
                      +\|P_{\sqrt s}(F-G)\|_2^2 .
\]
This proves (5).

The same \(G\) can be required to preserve signed comparisons.
Fix \(r\in K,\ 0<s\le r,\ s\in K,\ a_s=N_r/N_s\), and
\(Q_s=P_r-a_s P_s\). Include \(Q_s F/(c_r+a_s c_s)\) in the
list of scores. The same contrast bounds hold, and \(Q_s\) is
positive semidefinite by the Hermite multipliers \(r^n-a_s s^n\).
At a worst ratio (1) gives
\[
 \langle G,Q_sG\rangle-\langle T,Q_sT\rangle
 \ge \langle F-G,Q_s(F-G)\rangle-4(c_r+a_s c_s){\cal D}_q(p,q).
                                                               \tag{9}
\]
Indeed the left side with \(F\) in place of \(G\) is nonnegative.
The construction allows a continuum of such lower rates and all
the unsigned tests in (5) at once.

## WAP3. A quadratic allowance at a maximizer

Write \(V_r(q)=\sup_{G:q} S_r(G)\) over ordinary colourings. At any
balanced global maximizer \(F\) at \(r\), put
\(d_i(R)=\operatorname{dist}(R,\operatorname{supp}(p_i\mu))\).
For **every** balanced intermediate width function \(u\),
\[
\begin{split}
 S_r(F)-V_r(q)+\|P_{\sqrt r}(p-q)\|_2^2
 &\le c_r\,{\cal E}_q(p,u),\\
 {\cal E}_q(p,u)
 &=4{\cal D}_q(p,u)+\pi\int R|u-q|^2d\mu
       +2\int\sum_i d_i(R)(q_i-u_i)_+\,d\mu .                 \tag{10}
\end{split}
\]
The square uses the Euclidean norm. The intermediate law allows
rapid changes around a slowly varying perturbation. For \(u=p\)
the first cost disappears, and the last cost only charges insertion
in open intervals missing a label. For \(u=q\) this recovers the
unsigned bound of (5) at the given rate.

**Proof.** With \(U=P_rF\), \(F\) maximizes the linear payoff against
\(U\) among balanced partitions by the quadratic expansion. Thus
there are global prices \(b^*\) making the assigned labels winners,
by the same three-label argument as (6) on Gaussian space. At each
radius let \(a\) be these prices with absent labels reduced to touch
and put \(d^*=b^*-a\). Then \(0\le d_i^*\le c_r d_i\) almost everywhere.
In fact \(d_i^*\) is the minimum over angles of the gap between the
global winning score and that of \(i\). It is \(c_r\)-Lipschitz in
radius and zero on the support of \(p_i\mu\).

At the same radius let \(\lambda\) be the touching prices for \(q\).
Order \(\lambda-a\) as in (7), with gaps \(g_I\). At intermediate
prices \(a+t(\lambda-a)\), the margin for \(I\) has dropped by
at least \(t g_I\) from its value at zero. The initial margin reaches
both zero and \(g_I\) when the gap is positive, by touching at the
two ends. Thus for any assignments to winners of masses \(w_t\),
\[
                 p(I)-w_t(I)\ge t g_I/(\pi c_r R)
\]
for each positive gap, by the two traversals of the initial margin.
The function \(H_U\) on this segment is Lipschitz and its derivative
almost everywhere is \(-w_t\cdot(\lambda-a)\), by the supporting
inequality for any such assignment. Integrating gives
\[
 h_U(p)-h_U(q)
 \le\lambda\cdot(p-q)-\sum_I g_I^2/(2\pi c_r R).
\]
Split the linear term at \(u\). Use (8) for \(p-u\). In the
remaining part write \(\lambda=b^*-d^*+(\lambda-a)\). The constant
term integrates to zero. Since \(u-q\) has sum zero,
\((\lambda-a)\cdot(u-q)=\sum_I g_I(u(I)-q(I))\).
Complete squares using the last negative term. The two squared
subset differences are the squares of distinct singleton differences,
so their sum is at most \(|u-q|^2\). Use the assignment attaining
\(h_U(q)\) at each radius, double the bound and retain the radial
part of the nonnegative square in (5). This proves (10).

## WAP4. From one amplitude to a whole ray

Let \(q\) be a balanced reference profile with all entries at most
\(1/2\), and \(q_t=b+t(q-b)\), \(0<t\le1\). With \(h^2=1-r^2\),
\(R=h x,\ S=h y,\ d\nu(x)=x e^{-x^2/2}dx\), write
\(Z=q(R)+q(S)-2b\). Then
\[
 \frac{X_r(q_t)}{t^2}
 \le X_r(q)+\frac{h^2}{5}\iint
  1_{\{\text{two entries of }Z\text{ negative}\}}
       (\max_i Z_i)^3\,d\nu(x)d\nu(y).                         \tag{11}
\]
There are no assumptions about radial order or regularity.

Indeed use the [centred-arc sum and difference formula](THREE_CELL_ANNULAR_WIDTH.md#awc1-the-comparison-with-a-common-error-budget).
After division by \(t^2\), the integrand against \(h^2d\nu d\nu/4\)
is an average with probability density \(2(1-v)\) on \(0<v<1\) of
\[
 \sum_i Z_i^2 e^{a\cos\theta_i}
 -\sum_i Y_i^2 e^{a\cos(\pi v t Y_i)},\qquad
 Y=q(R)-q(S),\quad a=rxy,\quad
 \theta_i=\pi(2/3+v t Z_i).
\]
The second term with its minus sign is nondecreasing in \(t\).
The three angles lie in \([0,\pi]\) and sum to \(2\pi\).
With one negative entry of \(Z\), its angle is smallest and its
sine is largest. Indeed if it is below \(\pi/2\), the other two
supplementary angles sum to it. Otherwise sine decreases on the
whole range of the angles. Since the cube of the absolute negative
entry dominates the sum of the positive cubes, differentiating
the first sum gives a nonnegative derivative. With two negative
entries only the positive entry can contribute a negative derivative.
Its cosine is at most \(-1/2\), so the averaged derivative is at least
\(-(\pi/3) a e^{-a/2}(\max Z_i)^3\ge-(4/5)(\max Z_i)^3\).
Integrating up to \(t=1\) proves (11).

### A shared moment bound with the same scaling

Suppose now \(q=(w,(1-w)/2,(1-w)/2)\) with \(0\le w\le .342\).
On \(l\le r\le v\) put \(d_j=1-j^2\) and
\[
 \sigma=\frac{d_v}{1+2v/3},\qquad
 k=\frac{\pi l\sigma^3}{2d_l^2},\qquad
 R^2/2\ \sim\ \operatorname{Gamma}(3/2,\sigma)
\]
for the expectations below (shape and scale).
Let \(\theta=\pi w/2,\ \beta=\cos\theta/\pi\), and
\[
 B=\mathbb E\beta,\quad U=\mathbb E[\beta\sin\theta],
 \quad V=\mathbb E[\beta\cos\theta].
\]
If \(3U/V-\operatorname{ess\,sup}_{w>0}\tan\theta>.9\), then
for **every** ordinary realization \(G\) of \(q_t\)
\[
                 L_r(G)\ \ge\ \tfrac34 t^2\,2k(B^2-U^2-V^2).
                                                               \tag{12}
\]
The [half-width extraction GAC29 and its radial minorant](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#a-common-radial-block-budget-on-all-widths-at-most-one-half)
give this coefficient \(k\) times the first-mode deficit with
independent draws from the displayed law. All widths, including
those of \(q_t\), satisfy its half-width hypothesis.
Use subscripts \(t\) for the corresponding angles and expectations.
We have \(\pi V\ge\cos^2(.171\pi)>.73\), so \(3\pi U>.657\).
Since \(2\pi U_t=\mathbb E\sin(\pi w_t)\) is concave in \(t\),
\(3\pi U_t>.657\) also, using \(w_0=1/3\).
Now \(\pi V_t\le1\) and \(\tan(.171\pi)<.6\).
Hence [EP5](THREE_CELL_EQUAL_PAIR_ANGULAR_MOMENTS.md#when-the-pair-bounds-can-be-attained-simultaneously)
holds at every amplitude, including the permitted zero-width rows.
The shared first-mode loss is therefore bounded below by
\(2k(B_t^2-U_t^2-V_t^2)\).
For independent radii the bracket equals the expectation of
\(\beta_t(R)\beta_t(S)(1-\cos(\theta_t(R)-\theta_t(S)))\).
If \(w\le1/3\) then \(\pi\beta_t\ge\sqrt3/2\), and otherwise
\(\beta_t\ge\beta\). Thus \(\beta_t\ge(\sqrt3/2)\beta\), and
\(1-\cos(tu)\ge t^2(1-\cos u)\) for \(|u|\le\pi\).
This gives (12). Using different optimizing moments against
different partners would invalidate this calculation.

## WAP5. Exclusion inside the gap

Use either [the 140-annulus reference](three_cell_equal_pair_aligned_refined_inputs.json)
or [the 54-annulus reference](three_cell_equal_pair_aligned_inputs.json)
for \(q\), with any common permutation of labels. For \(0<t\le1\)
we have
\[
 S_r(T)-V_r(q_t)\ge m t^2,\qquad
 \begin{array}{c|c|c}
 q&r&m\\\hline
 \text{either}&[.95,.97]&10^{-7}\\
 \text{140 annuli}&.9613&2.3\cdot10^{-6}
 \end{array}                                                  \tag{13}
\]
In particular at the refined benchmark the angular cost in (12)
is above \(2.37\cdot10^{-6}t^2\), whereas the aligned advantage
is below \(4.55\cdot10^{-8}t^2\). The gain itself may be negative
at small amplitudes.

**Two applications to unrestricted shapes.** At any of the rates
of (13) every balanced \(F\) satisfies \(L_r(F)>X_r(p)\) if
\[
               4c_r{\cal D}_{q_t}(p,q_t)<m t^2 .              \tag{14}
\]
This follows from (5). By (10), no balanced maximizer, in particular
no worst ratio, can have a profile satisfying
\[
   c_r{\cal E}_{q_t}(p,u)
       <m t^2+\|P_{\sqrt r}(p-q_t)\|_2^2                       \tag{15}
\]
for even one \(u\). For example take \(u=p\) and suppose
\(\operatorname{supp}(p_i\mu)\) contains
\(\operatorname{supp}((q_t)_i\mu)\) for every \(i\). At .9613 for
the refined reference it suffices that
\(\int R|p-q_t|^2d\mu\le2.5\cdot10^{-7} t^2\),
since \(c_r<2.8\). On the entire band \(9\cdot10^{-9}t^2\)
suffices for either reference since \(c_r<3.19\).
No equality of two widths is required of \(p\).

Even (14) permits pure sections almost everywhere. Subdivide each
reference annulus into countably many intervals of physical length
at most \(\epsilon\), splitting at every original jump. In each
interval take **any** width function with the prescribed three total
masses there. For instance use three successive monochromatic rings.
The primitive vanishes at every jump and its TV norm inside a piece
is bounded by the mass of that piece. Thus
\({\cal D}_{q_t}(p,q_t)\le\epsilon\) independently of the number of
pieces. Taking \(\epsilon<m t^2/13\) suffices everywhere in the band.

**Positive aligned gains persist in the family.** For the refined
reference at full amplitude set
\(V_i^0(R)=2(P_r C_i(q))(R,\pi q_i(R))\), evaluating in radians
about the common arc centre. At \(r=.9613\),
\[
 X_r(p)\ge X_r(q)+\int V^0\cdot(p-q)d\mu
                -\frac{\pi c_r}{2}\int R|p-q|^2d\mu .           \tag{16}
\]
Indeed expand the quadratic form about \(C(q)\), dropping its
nonnegative last square. The derivative of the linear payoff in
width is twice the endpoint score by symmetry. Its Lipschitz
constant in width is at most \(\pi R c_r\) since the derivative
bound for a single indicator is half that for a contrast (subtract
\(1/2\) first). This proves (16). Thus every balanced profile
satisfying (14) at \(t=1\), \(\int V^0\cdot(p-q)d\mu\ge0\) and
\(\int R|p-q|^2d\mu\le 3\cdot10^{-9}\) has strictly positive
aligned gain and loses for **all** realizations.
For example exchange arbitrary sufficiently small bounded amounts
between labels 2 and 3 with integral zero and support in \([1,2]\).
The linear term vanishes by equality of the two reference scores.
One may also take any small balanced three-label direction supported
there, choosing its sign to make the linear term nonnegative.

### Evidence and limits

The [replay](check_three_cell_weighted_angular_prices.py)
uses the existing [polar sums](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)
and [curvature proof](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#a-continuous-comparison-of-the-two-stored-adverse-width-profiles).
It checks balance and \(0\le w\le .342\) exactly. With
\(a_0=2(\max w-1/3)\), the error in (11) is at most \(d_l a_0^3/5\)
on a rate interval \([l,v]\), since two negative entries force the
first entry to be positive. Subtract this allowance from the
coefficient in (12), calling the result \(A\). With
\(u(r)=\sqrt{1-r^2}/r\) and the existing upper curvature bound \(M\)
for \(-u X_r(q)\), a lower bound for
\(u(S_r(T)-V_r(q_t))/t^2\) is
\[
 \min_{j=l,v}u(j)(A-X_j(q))-M(u(l)-u(v))^2/8 .
\]
This follows by subtracting the chord of the quadratic of curvature
\(M\). Only the **unscaled** \(q\) enters the polar sums. The
calculation uses steps of \(1/800\) through .96625 and \(1/1600\)
thereafter, without any further radial subdivision. At .9613 use
\(l=v=.9613\) and (11)–(12) directly. The EP5 margin there also
exceeds .9.

Internal replay with Python 3 and python-flint 0.9.0, 120-bit Arb,
assertions enabled, from the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_weighted_angular_prices.py
~~~

After division by \(u(l)\) the uniform bounds exceeded
\(1.91\cdot10^{-7}\) and \(9.36\cdot10^{-7}\) respectively.
For the refined profile the replay also gives
\(1.54\cdot10^{-8}<X_{.9613}<1.55\cdot10^{-8}\) and
\(1.78\cdot10^{-6}<X_{.97}<1.80\cdot10^{-6}\), as used in (4)
and (16). These computations check the two reference inputs.
The family conclusions use (5), (10)–(12) and (16).

**Remaining obligation.** For a general balanced \(p\) outside these
regions one must still obtain a strict comparison. For example, a
sufficient step would be to force a violation of (2) for some choice
of weights and probes, or of (10) against a reference with a proved
deficit, whenever \(p\) is nonconstant and \(X_r(p)\ge0\) at a
putative worst ratio. No such covering argument is proved here.
Constant balanced widths have their own
[equality argument](THREE_CELL_COMPLETE_POLAR_BAND_080.md).
