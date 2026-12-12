# Separation of the actual triple ties at a worst ratio

Let \(A\) be an ordinary balanced planar three-cell maximizer at
\(r=\cos\theta\in[.899,1)\). Write \(T\) for the regular simplex,
\(N_B(u)=1-S_{\cos u}(B)\), and
\[
 W_B=2N_B(\theta)-N_B(2\theta),\qquad h=\sqrt{1-r^2},
 \qquad \lambda=h/r .
\]
Make the **additional** assumption \(W_A\le W_T\). It holds
for the [single minimum-ratio witness RR8–RR9](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
to any strict or equality failure. An arbitrary fixed-rate
maximizer need not satisfy this hypothesis by maximality alone.

Put \(U_i=T_r1_{A_i}\), let \(\beta\) be the centered stationary
prices with winners maximizing \(U_i-\beta_i\), and set
\(v=(1/3,1/3,1/3)\). Throughout the closed disk
\(D=\overline B_{.05}(0)\) we have
\[
 \operatorname{dist}_\infty(U(x),[v,v+\beta])\le1/2500
 \quad\Longrightarrow\quad
 \min_{|u|=1}\big\|\lambda\,DU(x)u\big\|_\infty>1/3000 .
                                                               \tag{PRJ1}
\]
For **every fixed target** on this segment, distinct preimages
in \(D\) are separated by more than \(2\lambda/25\). In
particular every adjusted triple tie in \(D\) is regular,
and no two can be within \(.08h/r\) of each other. This includes
ties at which no jump structure was assumed in advance. Rank
two gives all three strict sectors locally by the inverse
function theorem. In particular it excludes four-valent
junctions, cusps and short two-junction lenses in this disk,
the last when their two endpoints satisfy the separation
test. There is no hypothesis on arm lengths or on the
other junctions.

The [arclength alternative JA1](THREE_CELL_JUNCTION_ARCLENGTH.md)
applies on the larger disk of radius \(.1\) even without the
two-step inequality. Here we can treat every short connection
in the smaller disk by using actual posterior probabilities
in the predictor comparison. A single price vector applies
to all these observations.

## The allowed target region

Set
\[
 \begin{split}
 C_r &= N_T(\theta)-\theta/\pi-(1-r)/6,\\
 D_r &= \tfrac32\left[N_T(\theta)-
             \frac{\theta}{\pi}\exp\left(-\frac{.431^2}{1+r}\right)\right]
                  -(1-r)/3 .
 \end{split}
\]
For every maximizer at balance, independently of \(W_A\),
\[
             -\beta_i\le C_r,\qquad \beta_i-\beta_j\le D_r .     \tag{PRJ2}
\]
In fact the [volume support inequality VV8](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#strong-convexity-across-positive-masses)
gives for any mass vector \(m\)
\[
 2\beta\cdot(m-v)+(1-r)|m-v|^2
       \le \mathcal V_r(m)-S_r(A)
       \le \mathcal V_r(m)-S_r(T).
\]
Here \(\mathcal V_r\) is maximal agreement. Use the continuous
extension and the [binary endpoints in ILC2–ILC3](THREE_CELL_INTERNAL_CUT.md#use-the-two-binary-endpoints-to-price-finite-changes).
Taking \(m_i=0,\ m_j=m_k=1/2\) gives the first inequality.
Taking \(m=v+(e_i-e_j)/3\) and bounding the binary disagreement
at mass \(1/3\) from below gives the second. Both constants
are nonnegative by centering and the availability of both
orders of the labels. Hence for any point in the hypothesis
of (PRJ1), writing \(p_i^0=U_i(x)\), we have
\[
 p_i^0\ge1/3-C_r-1/2500,\qquad
 p_i^0-p_j^0\le D_r+1/1250,\qquad \sum_i p_i^0=1.               \tag{PRJ3}
\]
Retaining the first cut is important. A bound on the pair
differences alone gives only \(-\beta_i\le 2D_r/3\). At
\(r=.899\) that would allow a coordinate below \(.277\).
The symmetric endpoint raises the floor above \(.284\)
at an exact tie.

## A sharper upper bound for the predictor

Use the [posterior moment notation PM1–PM2](THREE_CELL_PREDICTOR_MASSES.md#keeping-the-three-gaussian-laws-together).
At the same \(x\) let \(s=\sqrt{3/2}\,h\), \(f_i(Z)=1_{A_i}(rx+sZ)\)
for standard planar \(Z=(X,Y)\), \(p_i=\mathbb E f_i\), and
\(m_i=\mathbb E Zf_i\). With \(t=|Z|^2/2\), \(d\mu=e^{-t}dt\),
write \(w_i(t)\) for its circular fraction, and
\[
 P_c(t)=ce^{-(c-1)t},\qquad
 p_i^0=\int P_{3/2} w_i\,d\mu,\qquad
 \bar u_i=\int P_{3r^2} w_i\,d\mu .
\]
The two-step triangle slack conditional on the middle point
is \(w\) in (BC2). Put \(Q_x=\tfrac12\mathbb E w(x+\lambda Z/\sqrt2)\).
The density ratio to the standard Gaussian is bounded by
completing the square, giving
\[
 Q_x\le \frac{W_T}{\lambda^2}
                   \exp\left(\frac{.05^2}{2-\lambda^2}\right).
\]
The actual predictor law differs from its centered version
\(\bar u\) in total variation by at most
\(V_r=.05\phi(0)\sqrt{2(1-r)/(1+r)}\). Indeed compare
Gaussian laws of standard deviation \(\lambda/\sqrt2\)
whose means differ by \((1-r)x\).
Let \(q_i\) be the minimum over the finite prices below of
\[
 2l\bar u_i+F_{t',l}(p_i)+B_{t',l}|m_i|^2 ,
\]
where \(t'\) is the reveal parameter. Formula (PM2) holds
for arbitrary masses here. The selected \(l\)'s all belong
to \([.31,.49]\). The same two probability vectors enter
all three terms, so necessarily
\[
 \sum_i q_i\ge
  1-2\left[\frac{W_T}{\lambda^2}
            \exp\left(\frac{.05^2}{2-\lambda^2}\right)+.18V_r\right].
                                                               \tag{PRJ4}
\]

### Uniform arithmetic up to correlation one

Retain the exact dependence of the simplex slack. Write \(t=1-r\)
in this paragraph, \(g(t)=\arccos((1-t)/2)^2\),
\(G(t)=(g(t)-g(0))/t\), and \(G(0)=2\pi/(3\sqrt3)\).
By the simplex formula \(N_T(\theta)=2/3-
3((\pi-\theta)^2-g(t))/(4\pi^2)\),
\[
 \frac{W_T}{\lambda^2}=
 \frac{3(1-t)^2}{4\pi^2(2-t)}
 \left[2\frac{\theta^2}{t}+2G(t)
                   -2(2-t)G(2t(2-t))\right].                    \tag{PRJ5}
\]
Both \(G\) and \(\theta^2/t\) are increasing. For the former
\(g'\) equals \(u/\sin u\) with \(u=\arccos((1-t)/2)\),
and for the latter use \(\sin(\theta/2)/(\theta/2)\).
All terms have finite one-sided limits. The bracket is
nonnegative by the triangle inequality for \(W_T\).

On each of the 17 rate intervals the verifier subdivides
\(t\) into 512 closed pieces \([v_0,t_1]\). For an upper bound
use \(v_0\) in \((1-t)^2\) and in the argument of the
subtracted \(G\), and \(t_1\) in all other occurrences.
Use monotonicity of \(N_T\) in angle, which follows from
the nonnegative Hermite weights, and separate lower bounds
on the subtractions in (PRJ2). The charges for the shift
and density ratio take their maximum at the lower rate.
Round the costs upward in units of \(10^{-7}\), so (PRJ3)
is weakened and the right side of (PRJ4) rounded down.

## Retaining the three posterior masses in the moment test

Assume a bad unit direction in (PRJ1), take it as the first
axis and put \(\nu=3/2\),
\(\eta=(2\nu-1)^{3/2}/\nu^{5/2}\).
If \(m_i=(X_i,Y_i)\), use
\[
 X'_i=X_i-\eta\mathbb E[XP_\nu f_i],\quad
 y_i=|Y_i|,\quad z_i=(X'_i)^2,\quad
 A_i=\int \frac{\sqrt{2t}}\pi\sin(\pi w_i(t))\,d\mu .
\]
Then \(\sum_i X'_i=0\) and
\(|X_i-X'_i|\le1/3000\), since the coefficient of
\(\lambda\partial_X U_i\) is \(\eta/\sqrt\nu\le1\).
In particular
\[
 |m_i|^2\le y_i^2+(201/200)z_i+201/3000^2.                    \tag{PRJ6}
\]
Apply [PM9](THREE_CELL_PREDICTOR_MASSES.md#subtract-the-same-direction-from-all-labels)
with \(k=.06461\). Its proof uses the circular support with
the subtracted term retained in \(X'_i\) and requires no
balance at \(x\). Thus \(y_i\le A_i\),
\(z_i\le k[(1+a^2)A_i-2ay_i]\) for \(a=0,.1,\ldots,1\), and
\(z_i\le(1+c)z_j+(1+1/c)z_k\) for the cyclic orders and
\(c=1/5,1/2,1,2,5\). Reorder so \(y_1=y_2+y_3\) and
\(y_2\ge y_3\) by vertical closure.

In place of eliminating the posterior masses using near balance,
keep (PRJ3) and impose for each price triple \(a,b,d\)
\[
 A_i+a p_i+b\bar u_i+d p_i^0
 \ \le\ \int C(a+bP_J+dP_\nu,\sqrt{2t})\,d\mu,\qquad J=3r^2,   \tag{PRJ7}
\]
where \(C(q,R)=\max_{0\le w\le1}(qw+R\sin(\pi w)/\pi)\).
This is pointwise maximization on one circle. Impose
\(\sum p_i=\sum\bar u_i=1\) too. The radial maximization
can only enlarge the feasible set. Each test still uses
the same masses, moment coordinates and nearly missing
direction for all three labels.

Here are the changes to the [integral and tree comparison PM10–PM12](THREE_CELL_PREDICTOR_MASSES.md#the-mass-constraints-survive-integration).

* Use 38 listed pairs \(a,b\) and three rational prices \(d\)
  per pair. Fix \(d\) at both endpoints of the \(J\)-interval.
  Interpolate the expression **before** maximization over widths.
  The \(L^1(\mu)\) bound \(4/J^2\) on the second derivative of
  \(P_J\) costs at most \(|b|(\Delta J/J_{\min})^2/2\).
  The density \(P_\nu\) is fixed. At each endpoint interpolate
  the angular scores on 480 equal radial panels in \([0,6]\).
  Use the exact radial chord weights, with chord error at most
  \((|b|J_{\max}(J_{\max}-1)+3|d|/4)(6/480)^2/8\).
  The remaining tail is at most \((|a|+7)e^{-18}+
  |b|e^{-18J_{\min}}+|d|e^{-27}\), by the same integration as PM10.
* For \(q_i\) take \(1000t'\in
  \{0,75,105,135,180,210,239,248,252,257,270\}\)
  and \(100l=31,33,\ldots,49\), omitting \((210,35)\).
  The checker tests the (PM2) even-degree condition for
  every retained pair, as well as positivity of \(B\).
  Use the upper chord of \(y_i^2\), (PRJ6), and the quadratic
  remainder bound (PM11) on each current \(p_i\)-interval.
  The curvature bound from (BC3) applies on all of \((0,1)\).
  Each price gives an upper bound on the same \(q_i\).
* Radial sorting gives \(1-(1-p_i^0)^{2/3}\le p_i\le(p_i^0)^{2/3}\).
  The rounded (PRJ3) bounds therefore allow the common root
  \([.195,.54]\) for \(p_i\). Take the lower bound in (PRJ3)
  and \(1/3+2(D_r+1/1250)/3\) with the rounded costs for \(p_i^0\).
  The \(y_i\) have upper bounds \(.4,.4,.2\) since
  \(A_i\le\phi(0)\). Use \([0,1]\) for \(A_i,\bar u_i,z_i\)
  by the moment bounds and \([-10,10]\) for \(q_i\) by the
  same estimates as in PM12.
* Each tree node either bisects a \(p_i\) or \(y_i\) interval
  and visits both closed halves, or supplies nonnegative
  multipliers \(w\) with denominator \(2^{40}\). For rows
  \(Mx\le b\) on that box \([L,H]\), the terminal test is
  \[
    -w^\top b+\sum_j\min((w^\top M)_jL_j,(w^\top M)_jH_j)>0 .
  \]
  The row combining (PRJ4) and all the upper bounds is essential.
  There are 4,390 certified terminal contradictions in total,
  covering every rate and the entire indicated moment relaxation.
  This proves (PRJ1). The cover tests a necessary condition for
  rank loss. It does not exclude regular ties.

## Separating preimages and transporting the count

Let \(x_-,x_+\in D\) have the same target on the segment
and distance \(l\lambda\), \(0<l\le2/25\). At the midpoint
use the joining direction and coordinates in units of \(\lambda\).
The second and third derivatives of each \(U_i\) in this
coordinate are bounded respectively by \(2\phi(1)\) and
\(\sqrt6/2\). Pair \(1_{A_i}-1/2\) with \(Z^2-1\) and
\(Z^3-3Z\) in the standard normal direction, using the
absolute first moment for the former and the second moment
for the latter. The midpoint scores are within
\(2\phi(1)l^2/8<1/2500\) of the common target.
The symmetric difference quotient vanishes, so the first
derivatives at the midpoint are at most
\(\sqrt6\,l^2/48<1/3000\). This contradicts (PRJ1).
In particular the separation uses the small neighborhood
of the segment, even though the price inequalities are
needed only at the target itself.

There is a uniform finite count even without a boundary
hypothesis. For any one target on the price segment there
are at most **383** preimages in \(D\). Indeed \(p_i^0<.391\)
at the target by (PRJ2) and the span bound on each rate slab.
The open balls of radius \(\lambda/25\) at its preimages
are disjoint. They lie in \(B_{.07}\) since \(\lambda<1/2\).
At distance \(t\lambda\) from a preimage, Gaussian translation
changes each score by at most \(\phi(0)t<.4t\) for \(t>0\).
The conditional two-step slack is at least one minus twice
the largest posterior probability, by dropping the nonnegative
agreement of the two outer labels. Each ball therefore consumes
at least
\[
  \lambda^2 e^{-.07^2/2}\int_0^{1/25}t(.218-.8t)\,dt
                  > .0601\lambda^2/384
\]
of \(W_A\), whose total is at most \(.0601\lambda^2\) by RR12.
This counts actual inverse images with the same target, even
if the associated junctions have opposite orientations.

For a conditional count set
\(H_s(x)=\Pr\{rx+sZ\in A\}\) in vector notation. Assume

1. \(U(\partial D)\) avoids the price segment \([v,v+\beta]\).
2. \(H_s(\partial D)\) avoids \(v\) for \(h\le s\le\sqrt{8/5}\,h\).
3. At the final width the degree at \(v\) in this disk is one
   in some choice of orientations.

Then there is exactly one adjusted triple tie in \(D\).
First continue the preimages in target from \(v+\beta\) to \(v\)
at the **actual** width, using (PRJ1). Next vary width at
the **balanced** target using (PM8) and (RR12).
The preimage count is locally constant along both paths
by compactness, boundary avoidance and the inverse function
theorem. The [balanced center bound BC1](THREE_CELL_BALANCED_CENTERS.md#statement-and-scope)
gives at most two solutions at the last width, so their signed
count forces exactly one. This argument requires no price
estimate at enlarged widths. Making the boundary and degree
conditions automatic throughout the gap, or excluding the
other regular configurations directly, remains open. Even
one central junction leaves the geometry outside the disk
and the stability comparison to settle.

## Replay

Run the [checker](check_three_cell_priced_junction_rank.py)
with the [integer certificate](three_cell_priced_junction_rank.json)
from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_priced_junction_rank.py
~~~

Replay checks adjacency and endpoints in integer units of
\(10^{-4}\), evaluates all enclosures with Arb and verifies
every multiplier and split. The endpoint \(1\) is used only
as a limit in (PRJ5). The optional generation mode uses
numerical prices and linear programming to propose the witnesses.
It writes the receipt only after checking the whole cover.
