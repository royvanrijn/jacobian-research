# A single central preimage without an incoming degree

For a balanced planar maximizer write \(r=\cos\theta\in[.899,1)\),
\(h=\sin\theta,\ \lambda=h/r\) and
\[
 H_s(x)_i=\Pr\{rx+sZ\in A_i\},\quad Z\sim\gamma_2,\qquad
 v=(1,1,1)/3 .
\]
The winner maximizes \(H_h(x)_i-\beta_i\), with centered prices
\(\beta\). Let \(T\) denote the regular three-sector partition.
Write \(N_A(t)=1-S_{\cos t}(A)\) and
\(W_A=2N_A(\theta)-N_A(2\theta)\). Disks below are closed.

**Central uniqueness.** Assume \(W_A\le W_T\), as holds at the
[single worst ratio RR8–RR12](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
For each fixed target on \([v,v+\beta]\) there is **at most one**
preimage under \(H_h\) in the disk of radius \(1/200\).
In particular, two adjusted triple ties there are impossible,
including two with opposite orientations. The conclusion needs
neither a degree nor boundary avoidance. It does not assert existence.

The following radii work in place of \(1/200\).
\[
 \begin{array}{c|c}
 \text{range}&\text{radius}\\\hline
 0<\lambda\le .0181&.1-5.2\lambda\\
 .0181\le\lambda\le1/8&.005\\
 \lambda\ge1/8&.04\lambda
 \end{array}                                                     \tag{UC1}
\]
On the first range the same conclusion holds for the balanced
target at **every** \(h\le s\le \sqrt{8/5}\,h\). An adjusted tie
starting in the stated disk continues to a balanced center at the
last width, with displacement below \(5.2\lambda\). This works
in reverse from a balanced center in that disk as well.

The argument has two parts. At the enlarged width we charge
an arbitrary three-label predictor using the known positive
and negative correlation comparisons on the **same local
partition**. This excludes the last pair left by
[BC1–BC7](THREE_CELL_BALANCED_CENTERS.md). To transfer this
information back to the actual winning scores we prove that all
rapidly moving receivers are close to each other. This gives
a displacement estimate even if a path has many fast segments.

## A centered bound for a predictor of arbitrary masses

For any ordinary planar three-label partition \(g\) with masses
\(m=\int g\,d\gamma_2\), we have
\[
       S_{11/20}(g)-|m|^2
       \le S_{11/20}(T)-1/3+.008 .                               \tag{UC2}
\]
We give the verification, since using the balanced theorem
directly on the predictor would impose a false constraint.

Put \(q=11/20,\ t=|x|^2/2,\ d\nu=e^{-t}dt\), and let \(p(t)\)
be the three angular fractions of \(g\), \(z=p-v\).
Use [circular rearrangement and the diagonal formula DV1–DV3](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md).
For arbitrary masses the constant Laguerre coefficient in
the radial gain is \(|\int z\,d\nu|^2=|m|^2-1/3\).
Subtract it and discard the nonnegative variances of the nonzero
angular harmonics. This gives
\[
 S_q(g)-|m|^2-(S_q(T)-1/3)
 \le \sum_{j\ge1} q^{2j}\left|\int L_jz\,d\nu\right|^2
                 -\int\mathscr D_x(p)\,d\nu,\qquad
 x=\frac{q^2}{1-q^2}t ,
\]
where \(\mathscr D_x=|p-v|^2-g_x(p)\) in the notation of DV1.

Use \(D(t)=.17\) for \(9x/16<.19\), and otherwise use
\(D(t)=d_*(9x/16)\) from the [RS2 table](THREE_CELL_RADIAL_SUPPORT_PRESSURE.md#diagonal-loss-and-its-directed-lower-row).
There \(\mathscr D_x\ge D(t)|p-v|^2\) by applying the pointwise
table at rate \(4/5\) and radius variable \(9x/16\). No balance
is used in that table. With \(G_{jk}=\int q^{j+k} L_j L_k\,d\nu/D\)
for \(1\le j,k\le12\), the radial sum is bounded by
\[
  \left((\operatorname{tr}G^{32})^{1/32}
                   +q^{26}/.17\right)\int D|z|^2\,d\nu .
\]
This follows from the Gram norm in \(L^2(D\,d\nu)\) and
Parseval on the remaining degrees. No projection off the mean
is made in \(G\). Integrating the powers of \(t\) by parts on
the constant rows gives a coefficient below .997.

On the first interval let \(E=16(.19)/9\) and take 320 panels
with endpoints \(x_j=E(j/320)^2\). For each \(x\) on a panel
lower bound \(\mathscr D_x\) by keeping polar degrees \(1\)
through \(12\) at its left endpoint. This uses the nonnegative
**sum over labels** in each degree in DV7 and the increase
of \(a_n(x)=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\) up to \(n/2\).
The resulting expression is
\[
 \sum_{i=1}^3\sum_{m=1}^{12} c_m
   \frac{\sin^2(m\pi/3)-\sin^2(m\pi p_i)}{(m\pi)^2},
 \qquad
 c_m=\sum_{\substack{m\le n\le12\\n-m\ {\rm even}}}
                a_n(x_j)2^{1-n}\binom n{(n-m)/2}.
\]
Maximize \(.17|p-v|^2\) less this expression over all triples
on the denominator-120 grid and add \(3\sum c_m/(4\cdot120^2)\).
Indeed, round each coordinate up or down preserving its mean
and the sum, using that the fractional parts lie in a cube
slice of integer sum whose vertices are integral. The lower
bound on each scalar second derivative of the maximized function
is \(-2\sum c_m\) and each rounding variance is at most
\(1/(4\cdot120^2)\). Thus the result is an upper bound on the
entire triangle. Weight by each panel's exact \(\nu\)-mass.
The total allowance is below .007758, proving (UC2).

## Charging the same nearby labels twice

For any balanced ordinary planar partition \(f\) and **any**
ordinary planar predictor \(g\), let \(b=\sqrt{3/8}\).
Centered Cauchy–Schwarz in the Ornstein–Uhlenbeck semigroup gives
\[
 \langle g,T_bf\rangle
 \le 1/3+
 \sqrt{(S_{15/22}(f)-1/3)(S_{11/20}(g)-|m|^2)} .
\]
In fact \((15/22)(11/20)=3/8\) and the constant term is
\(m\cdot v\). Bound the first centered factor by the
[unrestricted lower interval](THREE_CELL_COVERAGE.md#unrestricted-intervals)
at \(15/22\) and the second by (UC2).
[Heilman's Theorem 7.1](https://arxiv.org/pdf/2608.00333v1)
applies to the same three ordinary cells in dimension two at
\(-1/4\), giving \(S_{-1/4}(f)\ge S_{-1/4}(T)\).
Using the simplex formula now yields
\[
 \frac35[1+S_{-1/4}(f)-2\langle g,T_b f\rangle]
                         >.0327 .                               \tag{UC3}
\]
This step allows arbitrary dependence of the middle label on
the common observation.

For any ordinary planar partition \(A\), let \(w(y)\) denote
the conditional triangle slack of the three labels at
\(ry+hZ,y,ry-hZ\). It is nonnegative with Gaussian integral
\(W_A\). Put \(Q_a(x)=a^2\mathbb E\,w(x+a\lambda Z)\).
For \(a^2=3/5\) the identity BC2 identifies the left side of
(UC3) with \(Q_a(x)\) whenever \(H_{\sqrt{8/5}h}(x)=v\).
Here \(f(z)=A(rx+\sqrt{8/5}\,h z)\) and
\(g(z)=A(x+a\lambda z)\).

Consequently, even without ordinary balance or stationarity,
\[
 W_A\le.0601\lambda^2\quad\Longrightarrow\quad
 \#\{x\in B_{.1}:H_{\sqrt{8/5}h}(x)=v\}\le1.                     \tag{UC4}
\]
Indeed BC1 excludes separations at most \(1.55\sqrt{8/5}\lambda\).
For a more distant pair BC7 bounds the summed charges by
\[
 .0605\max_{0\le t\le1.55/2}
 \left(e^{-4t^2/3}+e^{-4(1.55-t)^2/3}\right)<.06339 .
\]
This contradicts \(2(.0327)=.0654\). The previous degree-one
conclusion at the enlarged width therefore requires a degree
only to establish existence. A degree of minus one would work
as well for that purpose.

## The actual price path and a short pair

Return to the maximizing hypotheses of (UC1).
Write \(U=H_h,\ Q=Q_{1/\sqrt2}\). From
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region),
for \(r\ge.992\) one has
\[
 -\beta_i\le.16\lambda,\qquad
 \max_i\beta_i-\min_i\beta_i\le.288\lambda,\qquad
 |\beta|_\infty\le.192\lambda .                                  \tag{UC5}
\]
Indeed \(N_T(\theta)\le3\theta/(2\pi)\), \(\theta\le\tan\theta\),
and the span coefficient in PRJ2 is bounded by
\(3(3/2-e^{-.431^2/1.992})/(2\pi)\). Use centering in the last step.

We shall use the following rank bound in either of the two regions
\[
 (\lambda\le1/8,\ |x|\le.005),\qquad
 (\lambda\le.0181,\ |x|\le.1).
\]
In each \(r\ge.992\). The test is
\[
 \left.
 \begin{aligned}
 U_i(x)&\ge1/3-.022\\
 U_i(x)-U_j(x)&\le.0435\qquad\text{for all }i,j
 \end{aligned}
 \right\}
 \quad\Longrightarrow\quad
 \min_{|u|=1}\|\lambda DU(x)u\|_\infty>.0102.                    \tag{UC6}
\]
The following are all changes to the directed
[PRJ3–PRJ7 calculation](THREE_CELL_PRICED_JUNCTION_RANK.md#retaining-the-three-posterior-masses-in-the-moment-test).

* Use the displayed floor and span in place of PRJ3.
  For both regions RR12 and the Gaussian square completion bound
  \(Q\le.0601\exp(|x|^2/(2-\lambda^2))<.0605\).
  The shift of the predictor law in total variation is at most
  \(V=\phi(0)|x|\lambda/\sqrt2\), since \(2r\le1+r\).
  In both rectangles \(1-2(Q+.18V)>.8787\). Use that last lower
  bound in PRJ4.
* Take the single interval \([.992,1]\) for the radial supports
  in PRJ7 and choose three rational prices per probe on the
  interval. In the bad direction substitute
  \(|m_i|^2\le y_i^2+1.09z_i+(109/9)(.0102)^2\) by Young's
  inequality. Retain the same remaining constraints, chord
  enclosures and initial boxes, with \(p_i^0\) between the
  stated floor and \(1/3+2(.0435)/3\). The directed tree has
  321 terminal contradictions and covers both closed halves at
  every split.

Suppose two preimages of a common target on the price segment
lie in \(B_{.005}\) for \(.0181\le\lambda\le1/8\). Write \(l\)
for their distance divided by \(\lambda\), so \(l\le .01/\lambda\).
At their midpoint each score differs from the target by at most
\(\phi(1)l^2/4\). The scaled derivative in the joining direction
has each entry at most
\[
                 [\phi(0)+4\phi(\sqrt3)]l^2/24
\]
in absolute value. These are the second derivative and symmetric
difference quotient bounds in PRJ, using the exact third derivative
bound \(\frac12\mathbb E|Z_1^3-3Z_1|=\phi(0)+4\phi(\sqrt3)\),
by integration at \(0,\sqrt3\).
For \(l=.01/\lambda\), the derivative bound is below .0102,
\(.16\lambda+\phi(1)l^2/4<.022\) and
\(.288\lambda+\phi(1)l^2/2<.0435\).
It suffices to check both endpoints by convexity. This contradicts
(UC6). For \(\lambda\ge1/8\) use the original PRJ1 separation
\(>.08\lambda\) directly, since \(.04\lambda<.05\).

## Where a balanced center can move quickly

For \(\lambda\le.0181\), consider the entire family
\(h\le s\le\sqrt{8/5}\,h,\ |x|\le.1\), with \(H_s(x)=v\).
Call a receiver fast if
\(\min_{|u|=1}\|(s/r)DH_s(x)u\|_\infty\le.06\).
For all such receivers, including those at different widths,
\[
                 Q(x)>.0336,\qquad
        \operatorname{diam}\{x\text{ fast}\}<1.6\lambda .        \tag{UC7}
\]
For the empty set we use diameter zero.

Here the [posterior rank calculation PM8–PM12](THREE_CELL_PREDICTOR_MASSES.md#uniform-rank-of-the-winner-scores)
applies on the larger disk. Its two localization requirements
are \(Q<.0605\) and predictor shift in total variation at most
.0066, both checked above. Thus the scaled least directional
norm exceeds .01 everywhere along the balanced path.
We also need the quantitative content of that calculation **below**
its contradiction threshold.

Take any unit direction, \(d_i=(s/r)\partial_u H_s(x)_i\),
and write \(D=\max_i|d_i|\). In the notation of PM9, with
\(\nu=3h^2/(2s^2)\), \(X'_i=X_i-(\eta_*/\sqrt\nu)d_i\).
The ellipse and closure rows for \(z_i=(X'_i)^2\) apply
without a smallness restriction on \(D\). In particular
\(|X'_i|\le\sqrt{.06461\cdot.4}<.161\). With the coefficient
\(\eta_*/\sqrt\nu\le1\), we have
\[
 |m_i|^2\le y_i^2+1.1z_i+.0011+.322|d_i|+d_i^2 .
\]
Use the second tree in PM12 with auxiliary costs defined by
substituting \(y_i^2+1.1z_i+.0011\) for the squared lengths.
These costs are in the same box \([-10,10]\) and satisfy
all its upper rows. The tree has **no other row on the
directional derivatives**. Hence the sum of these auxiliary
costs is below .876. To restore the true costs, increase by
at most \(B_{\max}\sum_i(.322|d_i|+d_i^2)\), where the
largest of the 42 coefficients in PM12 is below \(1.187\).
Since the three \(d_i\) sum to zero, \(\sum_i|d_i|=2D\)
and \(\sum_i d_i^2\le2D^2\). The same predictor-shift
charge as in PM12 therefore yields
\[
          Q(x)>.060812-B_{\max}(.322D+D^2).
\]
For \(D\le.06\) this exceeds .0336. If two fast receivers
were at least \(1.6\lambda\) apart, the BC7 packing argument
with \(a^2=1/2\) and distances in units of \(\lambda\)
would bound their total charge by
\[
 .0605\max_{0\le t\le.8}
          \left(e^{-t^2}+e^{-(1.6-t)^2}\right)<.06668 .
\]
This is less than \(2(.0336)\). Compactness gives the strict
diameter assertion. It matters that \(Q\) uses the **fixed**
width \(a\lambda\) in the receiver variable even when \(s\)
varies.

## Following solutions without boundary data

Assume \(\lambda\le.0181\). Start anywhere on the target
segment at width \(h\) and move linearly to \(v\). As long
as a solution remains in \(B_{.1}\), (UC5)–(UC6) allow unique
local continuation with displacement at most
\(.192\lambda^2/.0102\) for the entire target step or any
part of it.

Next keep the target \(v\) and increase the width to
\(\sqrt{8/5}\,h\). At every width the rank bound PM8 gives
local continuation. Differentiating the Gaussian density
in the width gives
\[
 s|\partial_s H_s(x)_i|
   \le\tfrac12\mathbb E\big||Z|^2-2\big|=2/\mathrm e .
\]
At a point outside the fast set, implicit differentiation
therefore gives \(|dx/ds|\le2/(\mathrm e\,r\cdot.06)\).
To bound displacement on any subinterval, use this speed
before the first and after the last fast point. Between
those two points use (UC7) once, irrespective of how
often the trajectory enters the fast set. If there are
no fast points use the speed throughout. Thus every
partial displacement from the start, including the price
step, is bounded by
\[
 \lambda\left[
 \frac{.192\lambda}{.0102}+1.6+
       \frac{2(\sqrt{8/5}-1)}{\mathrm e\cdot.06}\right]
              <5.2\lambda .                                      \tag{UC8}
\]
The same bound works backwards. It also applies if the start
is already balanced at any intermediate width.

From \(B_{.1-5.2\lambda}\) no such path can reach the boundary
of \(B_{.1}\). The inverse function theorem and compactness
therefore continue it all the way. Distinct preimages of a
fixed starting target at a common width stay distinct by
local uniqueness in reverse. This contradicts (UC4) for a
pair. Finally \(.1-5.2(.0181)>.005\), completing (UC1).

This argument eliminates pairs in the indicated disks. A proof
that the winner network must actually enter the disk with the
required three arms, and a comparison controlling the rest of
the partition, are still needed for a global conclusion.

## Replay

Run the [predictor bound](check_three_cell_center_charge.py)
and [transport check](check_three_cell_junction_transport.py)
with the [integer transport certificate](three_cell_junction_transport.json).
The checks use Arb. For both maxima in the packing steps use
1000 equal subintervals, taking the first summand at the left
endpoint and the second at the right. The transport option
`--generate` uses numerical proposals only. The existing
BC1, PM12, PRJ1 and RS2 checks are separate dependencies.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_center_charge.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_junction_transport.py
~~~
