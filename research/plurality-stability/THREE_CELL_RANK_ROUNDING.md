# Rounding Gaussian scores by rank at a worst violation

Write \(r=\cos\theta\), \(\sigma=\sin\theta\), \(k=\sqrt{\pi/2}\).
Let \(N_A(\theta)=1-S_r(A)\), \(T\) be the regular three-cell simplex,
\(P\) count Gaussian interfaces once and \(P_*=P(T)=3/(2\sqrt{2\pi})\).
Use \(d\) for the Gaussian probability of unequal labels.

There is a way to use the two-step rotation test to pay for the
junction in a sharp binary rounding. Where one score is a majority,
a random threshold first selects a set of eligible labels. A common
random order selects a winner. Near a tie the two leading labels
must become eligible together. Correcting this rule costs only a
multiple of the **shortfall from a majority**. That is exactly a
quantity bounded by the two-step test. The rule does not translate
a fixed tripod in score space.

For every ordinary planar balanced partition \(A\), put
\[
 W_A=2N_A(\theta)-N_A(2\theta).
\]
There is a random ordinary rounding \(B\) of its three noisy scores
satisfying, for \(0<\theta<\pi/4\),
\[
 \mathbb E P(B)\le k\cot\theta\,[N_A(\theta)+72 W_A],
 \qquad
 \Pr\{B(x)\ne A(x)\}\le\tfrac43(1-T_r1_{A(x)}(x)).
 \tag{RR1}
\]
Here \(1_{A(x)}\) denotes the indicator of the original cell containing
\(x\). No regularity or maximizing condition is imposed in (RR1).

Suppose \(0<\theta\le .001\) and
\[
 N_A(\theta)\le N_T(\theta),\qquad W_A\le W_T .
 \tag{R}
\]
There exists an **exactly balanced** ordinary partition \(B_*\) with
\[
 P(B_*)\le P_*+50\theta,\qquad d(A,B_*)\le36\theta.               \tag{RR2}
\]
No initial alignment or interface model is required. If \(A\) is
also a maximizer, then, in some simplex frame, its linear score
regret satisfies \(L_1(A)\le421000\theta\). The perimeter bound
concerns \(B_*\), not the original boundary.

Condition (R) is automatic at a smallest ratio of candidate to
simplex disagreement, including a tie if there is no strict
failure. This gives a joint test over the **entire** gap, without
assuming an optimality interval at twice the angle. The result
does not exclude all such maximizers.

## The threshold law

Write the three scores \(F_i=T_r1_{A_i}\) in decreasing order as
\(a\ge b\ge m\), and put \(s=b+m/2=(1-a+b)/2\le1/2\).
Use \(I(u)=\phi(\Phi^{-1}(u))\), \(p_0=\phi(0)\), and
\[
 G(u)=\int_0^u\frac{v}{I(v)}\,dv= I(u)+u\Phi^{-1}(u),\qquad 0<u\le1/2.
\]
Take \(G(0)=0\). Thus \(G(1/2)=p_0=1/(2k)\). The ratio \(u/I(u)\)
increases since \(I\) is concave with \(I(0)=0\), so \(G\) is convex,
\(kG(u)\le u\) and \(G'(u)\le k\).

Define
\[
 t=\Phi^{-1}(b)-\Phi^{-1}(m),\quad t_0=\tfrac43\log3,\quad
 f=\left(\tfrac{3-e^{3t/4}}{2}\right)_+,\quad
 \lambda=\min\{1,2(1-e^{-199(t-t_0)_+/500})\}.
\]
The scores are strictly positive. First set
\[
 B_0=(1-\lambda)G(b)+\lambda G(s),\qquad M_0=fG(m).
\]
These thresholds already work in the majority region.
To accommodate ties set \(d_0=(1-2a)_+\), \(z=d_0/m\in[0,1]\)
and interpolate
\[
 B'=(1-z^2)B_0+z^2G(s),\qquad
 M'=(1-z^2)M_0+z^2 fG(s).
\]
Then \(0\le M'\le B'\le p_0\). The thresholds coincide if \(b=m\),
and \(B'=p_0\) if \(a=b\).

Give the labels of ranks one, two and three eligibility heights
\(p_0,B',M'\), respectively. Draw one uniform level on \((0,p_0)\)
and one independent uniform ordering of all labels, for the whole
space. Select the first eligible label in that ordering. This uses
the priority rule of [Sharma and Vondrák, Algorithm 3](https://arxiv.org/pdf/1309.2729),
with different heights and a guaranteed eligible label. The binary
density is adapted from [Neeman, Lemma 2.4](https://arxiv.org/pdf/1309.1387).
The two transformations in \(t,z\) and the Gaussian estimates below
are needed here.

For a point with original label of rank one, the chance of change
is \(k(B'+M'/3)\). In the majority region this is at most
\(s+m/3\le1-a\). Otherwise use \(2/3\). For rank two, retention
has probability \(k(B'-M'/3)\ge 2kG(b)/3\).
The inequality \(1-2kG(b)/3\le4(1-b)/3\) holds by equality at
\(1/2\) and \(2kG'(b)\le\pi<4\). For rank three use \(m\le1/3\).
This proves the second assertion of (RR1).

The coarea formula gives
\[
 \mathbb E P(B)= k\int \left(|\nabla B'|+\tfrac23|\nabla M'|\right)d\gamma .
\]
Indeed the eligibility heights attached to fixed labels are locally
Lipschitz even across order changes by the tie identities. Away from
score ties a crossing at the second height changes the winner with
probability \(1/2\), and at the third height with probability \(1/3\).
The uniform level density is \(2k\). In strict order the two lower
heights are distinct and below the first. Ties are null by analyticity
and injectivity of \(T_r\), since the three masses are positive.
The expected perimeter on a null set is zero by coarea applied to
each height, since the winner boundaries are bounded in perimeter
measure by the sum of the eligibility boundaries. One may first
work on bounded open sets and then exhaust the plane.

## The pointwise price of a missing majority

Use \(|D u|=(\sigma/r)|\nabla u|\). By the
[Gaussian centroid bound LS2](THREE_CELL_LEVEL_SET_CHAIN.md#the-bound),
\(|D a|\le I(a)\), and similarly for \(b,m\).
Consequently \(|D s|\le(I(a)+I(b))/2\le I(s)\) by symmetry and
concavity. We have \(|D t|\le2\). We claim
\[
 |D B'|+\tfrac23 |D M'|\le b+m+72d_0.                         \tag{RR3}
\]

First bound the uncorrected cost by \(b+m\). For \(t\le t_0\),
\(\lambda=0\) and
\[
 |D M_0|\le fm+2|f'|G(m)
 \le m[f+\tfrac43 |f'|]=\tfrac32 m,
\]
using \(G(m)/m\le3G(1/3)<2/3\) and
\(|f'|=(3/4)(3/2-f)\) on the open first branch.
For \(t>t_0\), \(M_0=0\) and
\[
 |D B_0|\le b+\lambda m/2+2\lambda'[G(s)-G(b)]
 \le b+m[\lambda/2+k\lambda']\le b+m .
\]
Here \(\lambda'\le(199/500)(2-\lambda)\) and \(199k/500<1/2\).
The estimates hold almost everywhere, including flat level sets
by the Lipschitz chain rule.

When \(d_0>0\), \(b>1/2-m\) and
\(t\ge t_-(m)=(\Phi^{-1}(1/2-m)-\Phi^{-1}(m))_+\).
Write \(q=1-\lambda\), \(l=|f'|\). Use
\(|D z^2|\le2z(2p_0+I(m))/m\).
In the convex combination of the two gradients, replacing \(B_0\)
by \(G(s)\) in the preceding upper estimate costs at most
\(qm/2\) before multiplication by \(z^2\): the term from
\(\lambda'\) can only decrease. For \(M'\) charge the full new
term \(f/2+2lp_0\). Hence the additional cost divided by
\(d_0=mz\) is at most
\[
 \frac q2+\frac{2(f/2+2lp_0)}{3m}
 +\frac{2(2p_0+I(m))}{m^2}
       \left[\frac{qm}{4p_0}+\frac{2f}3(p_0-G(m))\right].            \tag{RR4}
\]
This vanishes for \(m\le1/3000\), since
\(t_-(1/3000)>t_0+(500/199)\log2\).
On each panel \([u,v]\) with \(v=1/3\) initially and \(u=.999v\),
use \(t_-(v)\) in the decreasing \(q,f\). Bound \(l\) by \(9/8\)
until \(t_-(v)>t_0\), then zero. Use \(u\) in the denominators
and in \(G\), and \(v\) in the other numerators. The directed
[scalar checker](check_three_cell_rank_rounding.py) gives an upper
bound below \(71.748\) on all 6905 panels. It also checks the
quantile and primitive constants. Run from the repository root
with python-flint 0.9.0, 144-bit Arb arithmetic.

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_rank_rounding.py
~~~

Finally take \(X,Z\) independent standard Gaussians and
\(X_\pm=rX\pm\sigma Z\). The sum of the two disagreements with
the central label less the disagreement between endpoints is
nonnegative, and is at least one whenever both endpoints differ
from the central label. Given \(X\) the latter event has probability
at least \((1-2F_{A(X)}(X))_+\ge d_0(X)\). The endpoint correlation
is \(\cos2\theta\). Thus \(\int d_0\,d\gamma\le W_A\), the shortfall
bound [TS1](THREE_CELL_TWO_SCALE_EXCESS.md#the-score-region-without-a-majority). Also
\(\int(b+m)d\gamma\le N_A(\theta)\), proving (RR1).
This uses angular subadditivity as in
[Kindler and O'Donnell, Theorem 2.4](https://www.cs.cmu.edu/~odonnell/papers/gaussian-noise-sensitivity.pdf)
and the [anchored three-point cut](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md).

## Uniform repair by changing the density

We give details because a small error in the label masses by itself
need not give an inexpensive translation. Let \(B\) have finite
perimeter, \(d(A,B)=D\le .003\), with \(A\) satisfying (R) and
\(\theta\le.001\). Let \(b_B\) denote its vector of masses and
\(c=(1/3,1/3,1/3)\). Set \(q=\cos(.25)\). On the centered label
plane define the symmetric matrix \(H_B\) by
\[
 v^\top H_Bv=\langle g_v,T_q g_v\rangle,\qquad
 g_v(x)=v\cdot(1_B(x)-b_B).
\]
Here \(1_B\) is the vector indicator. We have \(H_B\succeq .2 I\).
Indeed the step chain of angle \(.25\), subdivided into steps of
angle at most \(\theta\), gives
\(N_A(.25)\le3(.25+\theta)/(2\pi)<.120\) by Hermite monotonicity
and \(N_T(\theta)\le3\theta/(2\pi)\).
Then \(N_B(.25)\le .120+2D\). For unit \(v\), the variance of
\(g_v\) is at least \(1/3-D-2D^2\), and subtracting half the
expected squared difference under \(q\)-noise costs at most
\(N_B(.25)\), proving the claim.

Set \(v=H_B^{-1}(c-b_B)\), so \(|v|\le5\sqrt2 D<8D\) for \(D>0\).
Take the identity if \(D=0\). The smooth density correction
\(h=T_q g_v\) has mean zero and
\(\int 1_B h\,d\gamma=c-b_B\). Use
\[
 V=\int_0^\infty \nabla T_{qe^{-u}}g_v\,du,\qquad
 \operatorname{div}_\gamma V=-h .
\]
This follows from the semigroup generator by integration, as in
[the volume directions](THREE_CELL_NEAR_ONE_UNIFORM_VOLUME_REPAIR.md#volume-directions-from-the-smoothed-labels).
Since \(\max_i |e_i-b_B|\le\sqrt{2/3}+\sqrt2D<.83\),
\[
 \|h\|_\infty\le |v|,\quad
 \|\nabla h\|_\infty\le4|v|,\quad
 \|V\|_\infty\le2|v|,\quad \|\nabla V\|_\infty\le2|v| .
\]
For the last two estimates use the linear and quadratic Gaussian
derivative norms \(1,\sqrt2\), giving the factors
\(.83\arcsin q\) and \(.83\sqrt2\log(1/\sin(.25))\).

The time-dependent flow \(\Phi_t\) of \(V/(1+th)\), starting at
the identity, sends \(\gamma\) to \((1+th)\gamma\) for \(0\le t\le1\).
Indeed these densities solve the continuity equation, or one can
differentiate their pullbacks. This is the volume-form interpolation
of [Moser](https://people.math.harvard.edu/~dafr/M392C-2018-MorseTheory/Readings/Moser.pdf).
The displayed bounds give global existence on the plane. The speed is at most \(2.1|v|\) and spatial derivative at most
\(2.4|v|\) since \(|v|\le.024\).
The partition \(B_*=\Phi_1^{-1}B\) therefore has exactly the desired
masses. By the surface change of variables, its perimeter satisfies
\[
 P(B_*)\le(1+|v|)e^{2.4|v|}P(B)\le(1+32D)P(B).
 \tag{RR5}
\]
Indeed the tangential factor for the inverse map is its volume
Jacobian times \(|D\Phi_1^\top n_B|\) at the corresponding points.
The swept disagreement obeys
\(d(B,B_*)\le\int |V|\,dP(B)\le2|v|P(B)\).
To see this, integrate the variation in \(1_B(\Phi_t x)\);
for smooth approximations the change of variables cancels \(1+th\)
in the velocity. Apply Gaussian BV approximation to each indicator,
sum and divide by two. The bounded densities allow passage to the
limit. Neither estimate uses the initial centroid rank.

## Selection and the weighted disagreement of a maximizer

For \(\theta\le.001\), the
[angle derivative D3](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)
gives \(W_T\le .061\theta^2\). Indeed on \(0\le u\le.002\),
\[
 N_T''(u)\ge -\frac3{2\pi^2}+
  \frac{3}{2\pi}\frac{(3/4)\cos u}{(1-\cos^2u/4)^{3/2}}\frac16
 >-.061.
\]
Use the nondecreasing bracket in (D3), then integrate the second
difference. With \(N=N_A(\theta)\), (RR1) and (R) imply
\[
 \mathbb E P(B)\le P_*+6\theta,\qquad \mathbb E D\le2\theta/\pi .
\]

An actual maximizing \(A\) also satisfies
\[
 \int |x|(1-F_{A(x)}(x))\,d\gamma(x)\le 29 N.                    \tag{RR6}
\]
This estimate avoids a logarithm when transferring linear moments.
For an \(r\)-correlated pair \(X,Y\), let \(E=\{A(X)\ne A(Y)\}\) and
\[
 Z=(X+Y)/\sqrt{2(1+r)},\qquad U=(X-Y)/\sqrt{2(1-r)},\quad
 J=\mathbb E |Z|^2 1_E,\qquad K=\mathbb E |U|^2 1_E.
\]
Logarithmic differentiation of the joint density at fixed cells gives
\[
 K=2N+2(1-r)S'_r(A)+\tfrac{1-r}{1+r}(J-2N)\le 7N .
\]
Here \((1-r)S'_r(A)\le N\) by the Hermite series,
\(N\ge(2/3)(1-r)\) by balance, and \(J\le2\).

Use the preceding fields at \(B=A\), now with
\(v=H_A^{-1}\int 1_A(2-|x|^2)\,d\gamma\). Its norm is at most
\(5\sqrt{\mathbb E(2-|X|^2)^2}=10\). Only the infinitesimal field
\(V\) is used, with divergence \(-T_q g_v\).
The field \(x+V(x)\) has zero volume flux. Its first variation
of the cut vanishes. For precision, use maps
\(x\mapsto x+t(x+V(x))+V_w(x)\) with the same linear field
construction for a free two-dimensional \(w\). The mass derivative
in \(w\) is \(-H_A\), so exact balance requires \(w(t)=O(t^2)\)
by the implicit function theorem. These maps are diffeomorphisms
for small parameters by their derivative bounds. Pullback
derivatives of the Gaussian integrals are dominated by polynomials
times integrable Gaussians at fixed \(r\).

The dilation part of the cut variation is \(4N-J-K\). The remaining
part is bounded in absolute value by
\[
 |v|\mathbb E\big[1_E(8+2|Z|+2|U|^2)\big]
 \le 10(22N+2\sqrt{JN}).
\]
Indeed the two divergences cost at most \(8|v|\). For the sum-coordinate
term use \(\|V\|\le.83\arcsin(q)|v|<1.1|v|\), giving the bound
\(2.2|v|\,|Z|/\sqrt{2(1+r)}\le2|v|\,|Z|\). The difference-coordinate
term uses the Lipschitz bound on \(V\). Consequently
\(J/N\le224+20\sqrt{J/N}\), so \(\sqrt{J/N}\le28\).
By \(X=\sqrt{(1+r)/2}Z+\sqrt{(1-r)/2}U\), Cauchy–Schwarz
now proves (RR6).

For a maximizer let \(D_1=\int_{\{A\ne B\}}|x|\,d\gamma\). Otherwise
set \(D_1=0\). The pointwise change bound gives
\(\mathbb E D_1\le(4/3)\,29N<19\theta\) in the former case.
Choose an outcome with
\[
 P(B)+60D+D_1/4\le P_*+50\theta .
\]
This exists by the three expectation estimates. By
[the unequal-mass perimeter bound ER6](THREE_CELL_EDGE_EXACT_ROUNDING.md#a-lower-perimeter-bound-for-the-selection),
\(P(B)\ge P_*-30\sqrt2 D\), so \(D\le3\theta\), \(D_1\le200\theta\)
and \(P(B)<.65\). Now (RR5) costs at most \(21D\) in perimeter.
The swept disagreement and \(D\le3\theta\) give (RR2).

## Linear regret at the original maximizer

For a simplex frame use the three unit bisectors divided by \(\sqrt3\)
as linear scores \(c_i\). Put
\(L_1(C)=\int(\max_i c_i\cdot x-c_{C(x)}\cdot x)\,d\gamma\).
In a suitable frame
\[
 L_1(B_*)\le8400(P(B_*)-P_*).
\]
Here are details on the normalization. With \(\beta^2=W_1(B_*)\),
[Heilman's stable bubble bound, Problem 1.4 and Theorem 1.5](https://arxiv.org/pdf/1901.03934)
gives \(P_*^2-\beta^2\le600(P(B_*)-P_*)\), as in
[the perimeter comparison PSR3](THREE_CELL_NEAR_ONE_PACKED_SCORE_ROUNDING.md#quadratic-gaussian-three-bubble-stability).
Indeed \(w=0\), \(\epsilon=1/300\), and the ratio of
\(\sqrt{\pi/2}\) to the surface normalization \(\sqrt{2\pi}\)
is \(1/2\).

For \(\beta>0\), divide the centroid columns by \(\beta\).
The two singular values \(s_1,s_2\) obey \(s_1^2+s_2^2=1\).
Let \(x=s_1^2-s_2^2\), \(p=(s_1+s_2)/\sqrt2\), and let
\(\ell_i\) be the three pairwise distances of the normalized columns.
The three normalized label differences are equally spaced modulo sign,
so \(\ell_i^2=1+x\cos(2\alpha+2\pi i/3)\) in some order.
By the planar support formula used in PSR3,
\(\beta\le P_*\sum_i\ell_i/3\).
Thus
\[
 \tfrac32 x^2=\sum_i(\ell_i^2-1)^2
 \le (1+\sqrt2)^2\,6(1-\beta/P_*),\qquad
 1-p=\frac{1-\sqrt{1-x^2}}{2(1+p)}\le(1-1/\sqrt2)x^2 .
\]
The aligned score is \(\beta p\) by polar decomposition. It follows
that \(L_1(B_*)=P_*-\beta p\le8(P_*-\beta)\le14(P_*^2-\beta^2)\).
The same bound holds at \(\beta=0\).

Passing from \(B_*\) to \(B\) changes the mean assigned score by at
most \(3|v|\) with the repair parameter in (RR5). First replace
\(x\) by \(\Phi_1 x\) in the linear score, costing at most
\(2.1|v|/\sqrt3\). Then integrate against \((1+h)\gamma\), costing
at most \(\sqrt{2/3}|v|\) for the density change.
Passing to \(A\) costs at most \(D_1\), since distinct linear scores
differ by a unit vector. We obtain
\[
 L_1(A)\le8400\cdot50\theta+72\theta+200\theta<421000\theta.
 \tag{RR7}
\]

## A single worst partition and all angle tests

Suppose global optimality or its equality characterization fails.
Minimize the ratio \(N_C(u)/N_T(u)\) over ordinary balanced partitions
and \(0<u<\pi/2\). There is a nonsimplex minimizing pair \((A,\theta)\)
with ratio \(\alpha\le1\) and rate in the
[open gap](THREE_CELL_COVERAGE.md#unrestricted-intervals).
Indeed in a strict failure the two proved intervals restrict the
search for a value below one to a compact interior band. At each rate
[existence and dimension reduction](GAUSSIAN_FIRST_CONTACT_SLOPE.md)
allow the planar optimum, and continuity follows from the uniform
Hermite multiplier bounds on compact bands. In an equality-only
failure take any nonsimplex maximizer at such a tie. Hence
\[
 N_C(u)\ge \alpha N_T(u)\quad\text{for every balanced }C
                 \text{ and every }0<u<\pi/2,\qquad
 N_A(\theta)=\alpha N_T(\theta).
 \tag{RR8}
\]
In particular \(2\theta<\pi/2\) by the lower interval. This is
stronger than just taking a right endpoint of failure. Its value
need not be a tie. At the selected rate all the following
conditions hold **simultaneously**.

* Differentiating with the shape fixed gives
  \(S'_r(A)=\alpha S'_r(T)\) and \(S''_r(A)\le\alpha S''_r(T)\).
  Each balanced compact speed \(h\) in
  [the mixed variation G10](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#a-first-crossing-obstruction-at-the-level-of-hermite-weights)
  satisfies
  \[
    2|\textstyle\int gh\,d\nu|^2
       \le [\alpha S''_r(T)-S''_r(A)]Q_0(h).
  \]
  Indeed the nonnegative function for that Taylor test is now
  \(1-S_s(A_t)-\alpha(1-S_s(T))\), vanishing at \((r,0)\).
  Its shape Hessian and mixed derivative are unchanged.
* For every balanced competitor \(C\),
  \[
   W_A+[S_{\cos 2\theta}(C)-S_{\cos 2\theta}(A)]\le\alpha W_T .
   \tag{RR9}
  \]
  This follows by subtraction in (RR8). It implies (R) with
  \(C=A\). The choice \(C=T\) just recovers \(\alpha\le1\).
  A useful certificate must exploit the geometry of \(A\).
  In particular let \(U=T_{\cos2\theta}1_A\), and choose \(C\)
  by balanced priced assignment to \(U\). This is an ordinary
  assignment by analyticity as in
  [the price argument](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#compactness-and-the-price-vector).
  The bracket is exactly
  \(2\int U\cdot(1_C-1_A)\,d\gamma+
        \langle 1_C-1_A,T_{\cos2\theta}(1_C-1_A)\rangle\).
  Both terms are nonnegative, so any improvement consumes the same
  budget as the majority correction in (RR1).
* More generally for \(n\theta<\pi/2\), the \(n\)-step slack
  \(nN_A(\theta)-N_A(n\theta)\) plus the gain of any balanced
  \(C\) over \(A\) at \(\cos(n\theta)\) is at most \(\alpha\)
  times the corresponding simplex slack. At the half angle
  \(2N_A(\theta/2)-N_A(\theta)\) is at least \(\alpha\) times
  the simplex slack. No extrapolation of a fixed-rate exclusion
  enters these tests.

For instance if \(\theta\le10^{-48}\), (RR7) forces
\[
 \ell=L_1(A)^{1/3}+\sigma\sqrt{24\log(1/\sigma)}<10^{-14}.
\]
The first term is at most \(7.5\cdot10^{-15}\), and the increasing
second term is below \(10^{-45}\). Thus the
[phase clearing and common cuts theorem LR1–LR2](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)
gives a triangle with one crossing of each tag, on a common interior
component. In particular **absence of such a component** is excluded
for a worst witness at these angles. The count by itself does not control
the junctions. [The posterior rank comparison and KC6](THREE_CELL_PREDICTOR_MASSES.md#one-actual-junction-and-three-finite-tagged-arms)
give one apex and three fixed-tag arcs throughout these triangles.
Control of the exterior remains a separate question. The scale assumptions in the
[rotation argument](THREE_CELL_NEAR_ONE_ROTATION_GAUGE.md) still apply.

## A two-label cover after removing a small set

The same two-step budget has a geometric consequence for the
**original labels**. Let \(w(x)\) be the conditional mean of the
two-step slack given \(X=x\), so \(\int w\,d\gamma=W_A\).
For any \(L>0\), delete
\[
 E_L=\{x:w(x)\ge \tfrac16 e^{-13r^2L^2/2}\}.
\]
Then every disk of radius \(L\sigma\) meets at most two labels of
\(A\) off \(E_L\), and
\[
 \gamma(E_L)\le 6 e^{13r^2L^2/2} W_A .                           \tag{RR10}
\]
In particular at \(L=1/2\) under (R) for \(\theta\le.001\) this is
less than \(2\theta^2\). The exceptional set is common to all disks.
Neither label boundaries nor lower density estimates are inputs.

To prove this, choose observations \(x_i\) carrying the three
different labels in such a disk. In coordinates divided by
\(\sigma\), their conditional centers \(c_i=rx_i/\sigma\) lie
in a disk of radius \(l=rL\). Let \(C_i=A_i/\sigma\).
For every radial minorant \(0\le h\le\phi_2\) of the standard
planar density, reflection of the two conditional endpoints gives
\[
 w(x_i)\ge\int h(y-c_i)(1-2\,1_{C_i}(y))\,dy .
\]
Indeed restrict the nonnegative slack to this smaller density.
It is at least one minus the number of endpoints carrying \(i\).
Summing and using disjointness yields the integral of
\(\sum_i h(y-c_i)-2\max_i h(y-c_i)\) as a lower bound.

Use \(h(y)=\min(\phi_2(y),\phi_2(R e_1))\), \(R=\sqrt{13}\,l\).
In its layer integral the disks have radii \(t\ge R\) and weights
\(t e^{-t^2/2}/(2\pi)\,dt\). Their union has area at most
\(\pi t^2+pt+v\), by thickening the convex hull of the three
centers, where \(p\) is its perimeter and \(v\) its area. For
a segment use twice its length and for a point use zero. For
a triangle this follows by adjoining three rectangles and the
circular sectors of total angle \(2\pi\).
The three squared side lengths sum to at most \(9l^2\) by the
centroid identity, so \(p\le3\sqrt3\,l\). Also
\(v\le p^2/(12\sqrt3)\le3\sqrt3\,l^2/4\) by Heron's formula.
These constants give \(\pi R^2-2pR-2v\ge0\), and
\[
 3\pi t^2-2(\pi t^2+pt+v)
 \ge \tfrac\pi2(t^2-R^2)\qquad(t\ge R)
\]
since \(2p\le\pi R\). Integrating gives
\(\sum_i w(x_i)\ge e^{-R^2/2}/2\), which is impossible if all
three observations survived deletion. Markov's inequality proves
the measure bound.

For \(0<q<1\), let \(m_q=\min_i T_q1_{A_i}\) and put
\(\eta=13r^2(1-q^2)/\sigma^2\). The bound also implies
\[
 \int m_q^{1+\eta}\,d\gamma
 \le 6(1+\eta)(1+1/\eta)^\eta W_A.                              \tag{RR11}
\]
For each receiver choose \(L\) so the tail probability of its
\(q\)-window outside the disk of radius \(L\sigma\) is
\(\eta m_q/(1+\eta)\). At least one label inside that disk is
supported on \(E_L\), so the value of \(T_q w\) at the receiver is at least
\((\eta m_q/(1+\eta))^\eta m_q/[6(1+\eta)]\).
Integrate using invariance. At the original rate this controls a
high moment. At \(\eta=1\) it gives \(\int m_q^2\le24W_A\).
The pointwise disk conclusion permits missing labels that change
from disk to disk. In particular it does not rule out a thin
third phase inside the deleted set.

## How many regions can cover the central scores?

There is a topological restriction across the **whole gap**. It
counts regions covering a triangle of score values. Counting
preimages of just one value would be stronger.

Use the coordinates \((p_1,p_2)\) with \(p_3=1-p_1-p_2\) and define
\[
 d(p)=(1-2\max_i p_i)_+,\quad
 D_h=\{p\in\Delta_3:d(p)>h\},\quad
 \lambda=\sigma/r,\qquad 0<h<1/3 .
\]
Thus \(D_h\) is an open triangle and each coordinate in it is
greater than \(h\). Write \(F=(F_1,F_2,F_3)\) for the actual score
map in (RR1). Whenever \(r\ge .899\) and \(W_A\le W_T\), the
following statements hold.

* No three disjoint open subsets of \(B_{.05}\) can each map
  onto a set containing \(D_{.05}\). The same holds for
  \(B_{.13},D_{.04}\) and for \(B_{.30},D_{.02}\).
* For any of these pairs \(B_b,D_h\), suppose \(F(\partial B_b)\)
  misses \(\overline{D_h}\) and the degree in \(B_b\) at the
  balanced target is one, with orientations chosen accordingly.
  Exactly one connected component of \(B_b\cap F^{-1}(D_h)\)
  has nonzero degree. Its degree is one. For each regular target
  in \(D_h\) any further components with preimages have equal
  numbers of positive and negative preimages.
* For \(b=h=.05\), every component of \(B_b\cap F^{-1}(D_h)\)
  has diameter less than \(121\lambda\).

For a worst witness (RR8) with \(\theta\le10^{-48}\), the boundary
and degree hypotheses for \(b=h=.05\) are automatic. Its actual
adjusted triple ties in this ball all lie in the indicated preimage.
Thus if they are regular and separated by at least \(121\lambda\),
there is exactly one. Without that separation, every extra
regular cluster away from the degree-one component has zero
total index if the target is regular. Here clusters are defined
by these connected components. No spacing assumption is needed
for the degree or diameter statements themselves.

### A uniform bound from the simplex

Throughout \(r\ge .899\),
\[
 \frac{W_T}{\lambda^2}\le 2\beta_3<.0601 .                      \tag{RR12}
\]
To see this directly, set \(t=1-\cos u,\ x=\sin^2 u=t(2-t)\)
for \(0\le u\le2\theta\). Thus \(0\le t\le .4\) and \(x\le.64\).
By (D3),
\[
 N_T''(u)=\frac3{2\pi}\left[-\frac1\pi+
 \frac{2(1-t)}{\sqrt3}(1+x/3)^{-3/2}
 \left(\frac14-\frac{\arcsin((1-t)/2)}{2\pi}\right)
 +\frac{x}{3\pi(1+x/3)}\right].
\]
The two positive terms in the bracket sum to at least
\[
 (1-t)(1-x/2+x^2/8)\left(\frac1{3\sqrt3}+\frac{t}{2\pi\sqrt3}\right)
       +\frac{x}{3\pi}(1-x/3)
 \ \ge\ \frac1{3\sqrt3}-.065x .
\]
For the first inequality use \((\arcsin)' \ge1\) and the cubic
Taylor lower polynomial with quadratic and cubic terms
\(5x^2/24-35x^3/432\ge x^2/8\).
For the second, the left side less the right side is bounded
below by
\[
 t(.049-.112t)+t^3(.036-.053t)+t^5(.033-.012t)\ge0
\]
by expansion, using \(3.14159<\pi<3.14160\) and
\(1.73205<\sqrt3<1.73206\).
Consequently \(-N_T''(u)\le2\beta_3+.032u^2\).
Integrate at \(u=v+w\) over \(0\le v,w\le\theta\).
The result is \(W_T\le2\beta_3\theta^2+(7/6).032\theta^4\).
Now use \(\lambda^2=\tan^2\theta\ge\theta^2+2\theta^4/3\)
and \(2\beta_3>.060\).

### The score area and its multiplicity

The sharp planar bound on the ordinary Jacobian in these coordinates is
\[
 \lambda^2|\det\nabla(F_1,F_2)|\le J_*=\frac{P_*^2}{2\sqrt3}.
 \tag{RR13}
\]
Indeed \(v_i=\lambda\nabla F_i\) are the three Gaussian centroids
of the labels seen from the same receiver, with sum zero. No
balance is needed. Write \(s^2=\sum_i|v_i|^2\). For \(s>0\),
\[
 s\le \mathbb E\max_i(v_i/s)\cdot Z
   = \frac{\sum_{i<j}|v_i-v_j|}{2s\sqrt{2\pi}}\le P_* .
\]
The first inequality uses the actual labels, the equality is the
planar support formula in (RR7), and the last bound uses
\(\sum_{i<j}|v_i-v_j|^2=3s^2\). The determinant of
\(\sum_i v_iv_i^\top\) is \(3\det(v_1,v_2)^2\) and is at most
\(s^4/4\). This proves (RR13), including \(s=0\). Equality holds
at the vertex of a regular simplex.

Let \(n_b(p)\) count the preimages in \(B_b\). For \(r\ge .899\)
and \(W_A\le W_T\) the same partition satisfies
\[
 .0601>\frac{W_A}{\lambda^2}
 \ \ge\ \frac{e^{-b^2/2}}{2\pi J_*}
            \int_{D_h}n_b(p)d(p)\,dp_1dp_2.                     \tag{RR14}
\]
Use (TS1), the minimum Gaussian density on the ball and (RR13).
Change variables on the regular part of the score map by partitioning
it into countably many disjoint measurable pieces inside inverse
charts. Critical values are null by Sard's theorem. This is the
equal-dimensional area formula with weight \(d\).
In particular each full covering costs at least
\[
 c(b,h)=e^{-b^2/2}\frac{\sqrt3}{81}(1-3h)^2(1+6h).
 \tag{RR15}
\]
Indeed \(|D_z|=(1-3z)^2/8\) in these coordinates, so the integral
of \(d\) over \(D_h\) is \(h|D_h|+\int_h^{1/3}|D_z|\,dz\).
For the three pairs in order, \(3c(b,h)\) exceeds
\(.06017,.06108,.06069\), respectively.
These comparisons follow for example by using
\(e^{-u}\ge1-u+u^2/2-u^3/6\).
This proves the exclusion of three full coverings.

When the boundary misses the closed target triangle, the
preimage components inside the ball have compact closure there.
On each component the degree is constant on \(D_h\) since
boundary values lie in \(\partial D_h\). For a regular target
the preimages are isolated and finite by compactness, and their
signed count gives the degree. Hence the sum of absolute degrees
is at most two by (RR14)–(RR15). If their signed sum is one, the
absolute sum is odd and must be one. This argument also gives
a quantitative statement on **partial** extra coverings. The
fraction of \(D_h\), measured with weight \(d(p)\), having more
than one preimage is at most
\((.0601/c(b,h)-1)/2\) when the total degree is one. Indeed
multiple regular preimages then number at least three.

For the diameter bound take any two points in one such connected
open component, with direction of separation \(v\). Every line
perpendicular to \(v\) between their projections meets the
component. At such a point \(d(F)>h\), and the Lipschitz bound
for \(d(F)\) is \(2p_0/\lambda\). Along the line the integral of
\(d(F)\) is at least \(h^2\lambda/(2p_0)\), using only points
within \(h\lambda/(2p_0)\) of the ball. If \(D\) is the distance
of the two points, (TS1) gives
\[
 \frac D\lambda\le
 \frac{2\pi(2p_0)}{h^2}\exp\left[\tfrac12
       (b+h\lambda/(2p_0))^2\right]\frac{W_A}{\lambda^2}.
 \tag{RR16}
\]
For \(b=h=.05,\ \lambda<.49\), the right side is less than
\(121\) by (RR12). This estimate uses ordinary labels through
(TS1), with no differentiability assumption on their interfaces.

### Entry to the degree test

First, for every maximizing partition under (R) with
\(\theta\le.001\) the centered winning prices in the convention
\(F_i-\beta_i\) satisfy
\[
 |\beta|\le195N_A(\theta)<.094 .                               \tag{RR17}
\]
For unit centered \(v\) use the field \(V\) of (RR6) without
dilation. Its change of the cut is \(2\beta^\top H_Av\). Indeed
the mass derivative is \(-H_Av\). In the derivative of agreement
each endpoint gives the integral on the original labels of
\(F_i\operatorname{div}_\gamma V+\nabla F_i\cdot V\).
Subtracting \(\beta_i\) from \(F_i\) makes that integral zero,
by integration by parts on the Lipschitz maximum of the adjusted
scores, with its unique winning branch almost everywhere.
The bounded fields justify the integration by Gaussian cutoff.
The pullback bound in (RR6) for this same field gives an absolute
cut derivative at most \(22N+2\sqrt{JN}\le78N\).
Use \(H_A\succeq .2 I\). At an adjusted triple tie,
\(F_i=1/3+\beta_i\), giving a target in \(D_{.05}\).

Finally suppose \(\theta\le10^{-48}\) at (RR8) and orient the
frame by (RR7). On \(|x|=.05\) choose a label \(i\) with least
reference linear score. Its gap to the maximum is at least
\(\sqrt3|x|/2\), by the width of the equilateral triangle of
unit side. On \(B_{.01}(rx)\) this gap exceeds \(.03\).
Apply (LR1) at every point of that ball, with
\(R=5\cdot10^6\ell\le5\cdot10^{-8}\).
The gap to the maximum is 1-Lipschitz and vanishes on \(T_i\).
Thus the required balls of radius \(3R\) stay in \(B_{1/2}\)
at distance greater than \(\ell\) from \(T_i\). Phase clearing
gives absence of label \(i\) up to null sets there. Consequently
\(F_i(x)\le\exp(-.01^2/(2\sigma^2))<.05\).

The smooth reference map with entries proportional to
\(\exp(1000c_i\cdot x)\) has the same small coordinate on the
boundary. The straight homotopy misses \(\overline{D_{.05}}\)
there. The reference map has just one balanced preimage, at zero
with nonsingular derivative, giving the asserted degree.
This is the winding argument of
[JD1](GAUSSIAN_NEAR_ONE_JUNCTION_DEGREE_AND_COMPONENTS.md#degree-on-normal-fibers-of-every-reference-stratum)
with a fixed triangle of targets. In particular it works without
an inverse function bound at the actual price. The distinction
matters because a pair of opposite signs can disappear as the
target varies inside that triangle.

## Why improving the constant alone fails

For the specific rounding in (RR1), even at the simplex,
\[
 \liminf_{\theta\downarrow0}\frac{\mathbb E P(B)-P_*}{\theta}>0 .
 \tag{RR18}
\]
In particular replacing \(72\) by \(1/2\) in (RR1) is impossible.
Here we analyze the random rounding before any repair.

For each outcome let \(\mathcal E(B)\) be the Gaussian interface
integral of \(1-(c_j-c_i)\cdot n_{ij}\), with \(n_{ij}\) directed
from cell \(i\) to cell \(j\). It is nonnegative, since
\(|c_j-c_i|=1\). Gaussian integration by parts gives
\[
 P(B)-P_*=\mathcal E(B)-L_1(B).
\]
Indeed the divergence of a constant field \(c_i\) against the
Gaussian density is \(-x\cdot c_i\), and the mean winning linear
score is \(P_*\).

For each label \(j\) the rounding probability is at most
\(3000 F_j\). For the first rank use \(a\ge1/3\), and for the
second use \(k B'\le s\le3b/2\). For the last rank, if
\(m<1/3000\), either \(d_0=0\) or \(f=0\) by (RR4), so that
\(M'\le G(m)\). For larger \(m\) the bound is trivial.
On \(T_i\), the simplex score of \(j\ne i\) is at most
\(\Phi(-u/\lambda)\) where \(u=(c_i-c_j)\cdot x\ge0\).
Thus \(\mathbb E L_1(B)=O(\lambda^2)\) by integration of
\(u\Phi(-u/\lambda)\) on the positive half-line against the
bounded normal density.

On the other hand, at a third-height crossing, conditional on a
change, either of the two higher labels is equally likely to be the
previous winner. The two possible calibration normals, directed
towards the third label, have angle \(60^\circ\). Their average
has length \(\sqrt3/2\). Therefore coarea as in (RR1) gives
\[
 \mathbb E\mathcal E(B)\ge (1-\sqrt3/2)\frac{2k}3
                             \int|\nabla M'|\,d\gamma .
\]
For \(A=T\), after writing \(x=\lambda y\), the three scores are
\(p_i(y)=\Pr(y+Z\in T_i)\), independent of the rate. The function
\(M'\) in these variables is locally Lipschitz, equals \(p_0\)
at zero and tends to zero along an open pair ray at infinity.
It has strictly positive total variation on some fixed ball.
The last integral is therefore bounded below by a positive constant
times \(\lambda\) for small \(\lambda\). This proves (RR18).

### A necessary form of sharp score rounding

Consider any fixed random rule \(B(x)=b_\omega(F(x))\) with the
same law at all rates and a common seed throughout the plane.
Assume its outputs for \(T\) have locally finite perimeter almost
surely, \(\mathbb E L_1(B)=o(\lambda)\), and
\(\mathbb E P(B)\le P_*+o(\lambda)\). Then for almost every seed,
up to null sets in \(y\),
\[
 b_\omega(p(y))=\arg\max_i(c_i\cdot y-a_i(\omega)).
 \tag{RR19}
\]
If all labels occur the output is a translated tripod. A missing
label can be assigned price \(+\infty\).

In fact the partition in \(y\) does not depend on \(\lambda\).
On every bounded ball its expected unweighted orientation error
is zero by the same scaling as in (RR18) and
\(\mathbb E\mathcal E(B)=o(\lambda)\). Exhaust the plane. The
piecewise constant field of assigned vectors \(c_i\) now has
distributional derivative equal on each wall to
\((c_j-c_i)(c_j-c_i)^\top\) times length measure, by the BV
jump formula. It is the gradient of a convex function. To check
this, mollify, use symmetry to take potentials vanishing at zero
and positive semidefiniteness for convexity, then take a locally
uniform limit using the uniform Lipschitz bound as in
[the normal rigidity argument](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#a-uniform-strict-term-from-the-translation-gap).
All supporting planes with the same slope agree. The at most three
planes provided by the almost everywhere gradients recover the
function as their maximum, proving (RR19). The inverse chart from
\(p\) back to \(y\) is well defined by the
[translated simplex mass map PF1](GAUSSIAN_SCORE_SUPPORT_FLOW.md#a-graph-formula-for-the-functional-perimeter-inequality).

### Testing a signed determinant correction

One tempting way to use (RR14) is to charge the signed determinant
at each receiver. Even allowing the exact conditional two-step
slack and an arbitrary coefficient for the determinant does not work.
The obstruction persists with a divergence correction in the
inverse chart.

In the coordinates of (RR19) let \(e\) index the three rays of
\(T\), with unit outward tangent \(\tau_e\) and a unit normal
\(n_e=c_i-c_j\). For any smooth compactly supported probability
density \(\psi\) of tripod translations put
\[
 w_e(y)=\int_0^\infty\psi(y-s\tau_e)\,ds,\qquad
 k_e(y)=\int_0^\infty\phi_2(y-s\tau_e)\,ds,\qquad
 K=D_y\sum_i c_i p_i(y)=\sum_e k_e n_en_e^\top .
\]
The same proof works for smooth weights with
\(\partial_{\tau_e} w_e\) independent of \(e\).
The formula for \(K\) follows by moving the three flat walls.
It is positive definite. Fix any rate \(0<r<1\). At receiver
\(x=\lambda y\) let \(V=\lambda D_x\sum_i c_i F_i(x)\).
For \(F(x)=p(y)\), \(K^{-1}V\) is the derivative of the inverse
score chart composed with \(F\), in the scaled receiver
coordinates. The expected wall density in these coordinates is
\(\sum_e w_e(y)|n_e^\top K^{-1}V|\), by coarea on the translated
lines, locally wherever the derivative is invertible.
Indeed the normal coordinate of the translation fixes the level
of the line, and integrating its tangential coordinate up to the
receiver gives \(w_e\).

There are **no** real functions \(H,C\) and smooth vector
field \(b\) making
\[
 \sum_e w_e(y)|n_e^\top K^{-1}V|
 \ \le\ k(1-F_{A(x)}(x))
         +H(y)\det(K^{-1}V)+\operatorname{tr}(Db(y)K^{-1}V)+C(y)w(x)                         \tag{RR20}
\]
sharp at \(A=T\) and valid for all balanced ordinary partitions
with the same posterior at that receiver, on any open patch
where \(p_i(y)>1/2\) for a fixed \(i\). Here \(w(x)\) is the
actual conditional slack of (RR10). It suffices to require this
for small smooth wall changes leaving the central label untouched.
The trace is the ordinary spatial divergence of \(b\) composed
with the inverse score chart in scaled coordinates. There is no
Gaussian drift term in this test. A correction proportional to
\(d(p)\) would vanish on this patch.

To prove this claim, use coordinates \(u\) obtained by dividing the
physical source point by \(\sigma\). The conditional density is
\(\phi_2(u-y)\). In these coordinates the model is still \(T\),
\(V=K\), and the two sampled endpoints are \(u,2y-u\).
On one ray at a time make compact normal variations away from
the vertex. Impose both ordinary and conditional masses exactly.
The ratio of the two densities along \(s\tau_e\) is
\[
 R(s)=\sigma^2\exp(r^2s^2/2-s\tau_e\cdot y+|y|^2/2).
\]
It is nonconstant on every open interval. Two bump directions
at distinct ratios therefore give an invertible mass derivative.
The implicit function theorem realizes every smooth compact
speed annihilating the two linear mass rows by exact variations
of both signs. The correcting parameters have zero first
derivatives for such speeds.

Put \(W=\sum_e w_e n_en_e^\top-Db\). The derivative of the left
side less the determinant and divergence terms at \(V=K\) is
\(\operatorname{tr}[(W-HI)K^{-1}\delta V]\).
By the conditional centroid formula the variation of \(V\)
along a ray has integrand \(n_e(s\tau_e-y)^\top\), up to a
common sign, against speed times conditional density. The
resulting scalar coefficient is affine in \(s\).

Meanwhile \(w(x)=1-2p_i(y)+\Pr\{\text{endpoints agree}\mid x\}\).
Choose a ray separating \(i\) and \(j\). The reflected point
\(2y-s\tau_e\) starts strictly inside \(T_i\), since \(p_i>1/2\)
forces positive margins against both other labels. Its margin
against \(j\) stays positive and constant, and its margin
against the third label decreases linearly through zero.
The derivative of the endpoint agreement therefore adds, up to
sign, \(2C(y)1_{\{s<s_0\}}\) to the scalar coefficient, for
some \(s_0>0\). One may support all bumps away from this
crossing on either side. The two reflected strips then have
no common changed points for sufficiently small deformations.

At equality the resulting coefficient must lie in the span of
\(1,R(s)\), by annihilation of the common kernel of the two
mass rows. The step forces \(C(y)=0\), since that span consists
of continuous functions. On every ray the affine coefficient
must then be constant, since \(R\) is not affine on any interval.
Thus \(\tau_e^\top(W-HI)K^{-1}n_e=0\) for all three rays.
The matrix has three distinct eigenlines in the plane and is
scalar. Consequently
\[
 W=aK+HI,\qquad a L+H=k(1-p_i),
 \qquad L=\operatorname{tr}K .
\]
The relation for the trace uses equality in (RR20). In particular
\(H=\operatorname{tr}W-k(1-p_i)\) and \(a\) are smooth.

Use the cofactor matrix without transposing it. In dimension
two it is linear and takes \(n_en_e^\top\) to
\(\tau_e\tau_e^\top\). The row divergences of the cofactor of
\(Db\) vanish by commutation of derivatives. The row divergences
of the cofactors of \(W\) and \(K\) also vanish, since the sums of
\(\tau_e\partial_{\tau_e} w_e\) and
\(\tau_e\partial_{\tau_e} k_e\) vanish by the common derivative
property and \(\sum_e\tau_e=0\). Taking row divergences of
\(\operatorname{cof} W=a(LI-K)+HI\) now gives
\(\nabla H=-(LI-K)\nabla a\).
Also \(\nabla L=-Ky\) by differentiating the normal Gaussian
factors in \(k_e\), while \(\nabla p_i=2Kc_i\) by the choice
of label vectors. The gradient of the equality for \(aL+H\)
therefore gives
\[
 \nabla a=a y-2k c_i .
\]
This is impossible on an open set. The vector field
\(-2k e^{-|y|^2/2}c_i\) would be the gradient of
\(e^{-|y|^2/2}a\), but has nonzero curl off the line through
\(c_i\). This proves the obstruction.

The quantifier in (RR20) is local in the receiver. The variations
preserve the two mass vectors at this receiver, with ordinary
balance exact, but do not preserve all other posteriors or the
stationary winner equation. The proof does not obstruct a signed
integral that couples receivers, or a test restricted to actual
maximizers. This distinction also separates (RR20) from the
[conditional agreement obstruction](GAUSSIAN_BELLMAN_LOCAL_STATE_RIGIDITY.md).

## What sharpness requires

The new upper bound removes a packing hypothesis for the rounded
partition, even at a hypothetical violation with no proved upper
anchor at the doubled angle. It does not settle the sign of the
junction term. In fact, with \(\beta_3>0\) from
[the expansion D4](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex),
\[
 k\cot\theta\,[N_T(\theta)+C W_T]
  =P_*+k(2C-1)\beta_3\theta+O(\theta^2).
\]
Thus even a sharp lower estimate \(P_*-O(\theta^2)\) for the mean
perimeter would leave a linear loss with the coefficient in (RR1).
At a ratio minimizer the upper estimate is multiplied by \(\alpha\).
It cannot rule out \(1-\alpha=o(\theta)\) or \(\alpha=1\).
A sharp comparison must also distinguish the actual simplex
junction from a more expensive junction or a return. A sufficient
remaining test would be to force the left side of (RR9) above
\(\alpha W_T\) for one balanced rearrangement of each nonsimplex
candidate satisfying the other conditions. This is an open
implication. No unrestricted endpoint is moved here.
