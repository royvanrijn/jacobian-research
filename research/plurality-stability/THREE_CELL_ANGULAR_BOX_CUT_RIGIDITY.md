# Angular rigidity at a polynomial width scale

Let \(\mathbb T=\mathbb R/\mathbb Z\), with variable in turns
and probability measure \(dx\). Fix \(a>0\), \(0<m\le1/3\), and
\(p,q\in\Delta_3\) with all their entries at least \(m\).
For \(K_a(x)=e^{a(\cos(2\pi x)-1)}\), consider the maximization of
\[
  S_a(f,g)=\sum_{i=1}^3 \langle f_i,K_a*g_i\rangle
\]
over simplex-valued assignments of masses \(p,q\). Define
\[
 v=1-e^{-2a\sin^2(\pi m)},\qquad
 L=2\pi\sqrt{a/e},\qquad
 b=\min\{m/4,v/(8L)\},\qquad
 s=\frac{vb}{2368}.
\]
All maximizers are consecutive arcs of the same cyclic order if
\[
  \delta:=|p-q|\le
  \sqrt{\frac{\pi a}{40}}\,s^2 e^{-4\pi^2 a s^2}.                 \tag{BC1}
\]
For each fixed \(m>0\), the width tolerance in (BC1) is of order
\(a^{-1/2}\) as \(a\to\infty\). It is conservative in magnitude.
The comparison retains the full von Mises kernel. It replaces the
first-mode preliminary approximation in the
[near-diagonal angular theorem](THREE_CELL_NEAR_DIAGONAL_FULL_ANGULAR.md).

For the raw kernel \(e^{a\cos(2\pi x)}\), let \(D_a(p,q)\)
be the independent centered-arc gain minus the maximum.
Set
\[
 c_i=\frac{e^{a\cos(\pi(p_i-q_i))}
                   -e^{a\cos(\pi(p_i+q_i))}}{2\pi^2},
 \qquad C=c_1+c_2+c_3 .
\]
Under (BC1), the full quadratic in the physical arc phase has the
error estimate
\[
 \left|D_a(p,q)-\frac{\pi^2}{2C}
         \sum_{\{i,j,k\}=\{1,2,3\},\,i<j}
           c_ic_j(p_k-q_k)^2\right|
   \le \frac{(1+2/e)\pi^2}{8}\,a e^a\,\delta^4 .                \tag{BC2}
\]
The condition and comparison apply to the angular pair independently
of how its two slices were supplied by a radial profile.

## Two useful box lengths from the full positive kernel

Write \(S^*_a(p,q)\) for the value of independently centered arcs.
Each arc has its stated mass and may overlap the other labels in this
scalar reference. A trial with consecutive arcs of the same order
has normalized gain at least \(S^*_a(p,q)-\delta^2/12\).
Indeed the three relative phase shifts in radians can be chosen to
have zero arithmetic mean and summed squares \(\pi^2\delta^2/3\).
For each label the centered arc pairing is even in relative phase
and its second derivative is an endpoint difference of four values
of \(K_a\), divided by \(4\pi^2\). Its absolute value is at most
\(1/(2\pi^2)\), since \(0\le K_a\le1\).
Taylor's formula gives the trial bound. The same value bound holds
for a maximizing pair, which exists by weak compactness and compactness
of angular convolution.

The convolution by \(K_a\) is positive semidefinite. For instance,
expand \(e^{a\cos\theta}\) in powers of \(\cos\theta\), each of
which has nonnegative Fourier coefficients.
The total of the two self deficits of a maximizing pair is therefore
bounded by
\[
\begin{aligned}
 &(S^*_a(p,p)-S_a(f,f))+(S^*_a(q,q)-S_a(g,g)) \\
 &\qquad\le S^*_a(p,p)+S^*_a(q,q)-2S_a(f,g)
     \le \delta^2+2(\delta^2/12)=7\delta^2/6 .
\end{aligned}
\]
For the last inequality, subtract \(2S_a^*(p,q)\).
The remaining quadratic is the kernel energy of the differences
between each width-\(p_i\) and width-\(q_i\) pair of centered arcs.
It is at most \(\sum_i|p_i-q_i|^2\) by the unit peak bound.

For \(0<h\le1/2\), let \(K_h^{\rm box}(x)=1_{\{|x|\le h\}}\).
Define \(B(h)\) as the sum of the two self rearrangement deficits
and the cross rearrangement deficit for the maximizing pair, using
this box kernel. All nine scalar deficits are nonnegative by
circular rearrangement, which applies to fractional assignments as
well by the fixed-mass version. The layer identity
\[
 K_a(x)=K_a(1/2)+\int_{|x|}^{1/2} w_a(u)\,du,\qquad
 w_a(u)=2\pi a\sin(2\pi u)K_a(u)
\]
and the trial estimates give
\(\int_0^{1/2} w_a(u)B(u)du\le5\delta^2/4\).
[Christ and Iliopoulou, Theorems 1.1 and 1.5](https://arxiv.org/abs/1808.08368)

The choices of \(b,s\) imply \(s\le m/9472<1/8\).
For \(u\in[s/2,2s]\), use \(\sin(2\pi u)\ge4u\) and
\(\cos(2\pi u)\ge1-2\pi^2u^2\). On \([s,2s]\) these yield
\[
 w_a(h)\ge 8\pi a s e^{-8\pi^2 a s^2},\qquad
 \frac12w_a(h/2)\ge 2\pi a s e^{-8\pi^2 a s^2}.
\]
Thus
\[
 \frac1s\int_s^{2s}[B(h)+4B(h/2)]\,dh
 \le \frac{5\delta^2}{2\pi a s^2e^{-8\pi^2 a s^2}}\le s^2/16.
\]
There is one \(h\in[s,2s]\) with both \(B(h)\le h^2/16\)
and \(B(h/2)\le (h/2)^2/16\).
Also \(\delta\le s\) under (BC1), since \(y e^{-8\pi^2 y}\) has
maximum \(1/(8e\pi^2)\) for \(y\ge0\).

## Coarea makes a single arc, then orders the arcs

For a single label with density \(f\) and mass \(p_i\), write
\[
 D_f(u)=2p_i-2\int f(x)f(x+u)\,dx .
\]
The fractional pointwise identity \(r+s-2rs\ge|r-s|\) for
\(r,s\in[0,1]\) gives \(D_f(u)\ge\|f-f(\cdot+u)\|_1\).
For an interval of mass \(p_i\), \(D_f(u)=2u\) while
\(0\le u\le\min(p_i,1-p_i)\).
For a general density the self deficit for the box of length
\(t\le\min(p_i,1-p_i)\) is
\(\int_0^tD_f(u)du-t^2\).
Consequently at our two selected scales,
\[
 \int_0^h D_f\le 17h^2/16,\qquad
 \int_0^{h/2} D_f\le 17h^2/64.
\]
At \(3h/4\), the nonnegative box rearrangement deficit gives
\(\int_0^{3h/4}D_f\ge9h^2/16\). Select \(t\in[3h/4,h]\)
with \(D_f(t)/t\le16/7\) by averaging against \(t\,dt\).
For the box smoothing \(u_t=t^{-1}1_{[-t/2,t/2]}*f\),
\[
 \int |u_t'|\le D_f(t)/t\le16/7,\qquad
 \int [f(1-u_t)+(1-f)u_t]
      =\frac2t\int_0^{t/2}D_f(u)\,du\le 17h/24 .
\]
The derivative identity follows by differentiating the integral at the
two box endpoints. For any threshold \(z\in[1/5,4/5]\),
\[
  \|1_{\{u_t>z\}}-f\|_1
     \le 5\int [f(1-u_t)+(1-f)u_t]\le 85h/24 .
\]
Since \(h\le2s\le m/4736\), every such threshold set has nonzero mass
and nonzero complement. One-dimensional coarea gives some such
threshold with perimeter two. Otherwise the coarea integral would
be at least \(4(3/5)>16/7\). Here finite-perimeter sets on a circle are
unions of intervals, and each component contributes two to perimeter.
This produces an arc. Adjust one endpoint to restore the desired
mass, at cost no more than its mass mismatch, to obtain an arc
at \(L^1\) distance at most
\(\eta:=85h/12\) from \(f\).
The argument uses the ordinary thresholds of a fractional smoothing,
so it does not require the maximizing pair to have been purified.

Apply this to each label of the \(f\) slice.
The individually fitted arcs \(J_i\) have exactly their ordinary
masses, and hence overlap pairwise in mass at most \(\eta\).
Indeed on \(J_i\cap J_j\), \((1-f_i)+(1-f_j)\ge1\),
and each integral \(\int_{J_i}(1-f_i)\le\eta/2\) by equal
masses. List the arc starts in cyclic order, with gaps \(a_i\)
from a start to the next start. If \(a_i<p_i\), then the
intersection with the next arc has mass at least
\(\min(p_i-a_i,p_{\rm next})\). Since \(\eta<m\), we have
\(p_i-a_i\le\eta\). As the three start gaps and the masses
both sum to one, each \(a_i-p_i\le2\eta\).
Keep the first start and lay out consecutive arcs in this
order with the stated masses. The other two starts move through
at most \(2\eta\), because the second prefix error is the
negative of the remaining error. This gives per-label
\(L^1\) distance at most \(5\eta\) from \(f\) to the same
consecutive-arc reference.

To compare the \(g\) slice with this reference, put \(H=h/2\).
For each label let
\(D_{fg}(u)=p_i+q_i-2\int f_i(x)g_i(x+u)\,dx\).
It dominates the shifted \(L^1\) difference.
The cross box deficit at \(H\) is half the excess of
\(\int_{-H}^{H}D_{fg}\) over its centered-arc value.
For those arcs the shifted disagreement is at most
\(|p_i-q_i|+2|u|\). Therefore
\[
 \frac1{2H}\int_{-H}^{H}D_{fg}\le\delta+17H/16.
\]
Averaging the shifts of \(g_i\) over that box costs at most an
additional \(17H/16\) in \(L^1\), by its self deficit bound.
Thus \(\|f_i-g_i\|_1\le\delta+17h/16\).
Both slices are within
\[
  5\eta+\delta+17h/16<74s
\]
per label of the consecutive-arc reference.

## Exact winner intervals and curvature

Let \(U_i\) be the reference arc scores and let \(\beta_i^0\)
be the scores at their own endpoints. Each adjusted reference
score is positive inside its arc and negative outside.
The derivative magnitude at an endpoint is
\(K_a(0)-K_a(p_i)\ge v\), and its angular derivatives in turns
satisfy \(\|U_i'\|_\infty\le1\), \(\|U_i''\|_\infty\le2L\).
The last estimate comes from differentiating the endpoint formula
for \(U_i'\). For the underlying kernel,
\(|K_a'|\le2\pi\sqrt{a/e}\) because
\(\sin^2 \theta\le2(1-\cos\theta)\) and
\(\max_{z\ge0}\sqrt z\,e^{-z}=(2e)^{-1/2}\).
Over a collar of half-width \(b\) each arc's reference boundary
slope thus has magnitude at least \(v/2\).
Outside its own collars the signed price-adjusted score
has magnitude at least \(vb/2\), by strict decrease of the
centered arc score in distance. In any shared boundary collar the
spectator stays below \(-vb/2\), since all three widths are at
least \(m\) and \(b\le m/4\).

Write \(E=74s\). The actual scores differ from the reference
in \(C^0\) by at most \(E\) and their derivatives differ by at
most \(LE\). Each slice, as a maximizer of the linear assignment
with the other held fixed, has mass prices at which positively
assigned labels are pointwise winners. This follows by the
supporting plane for the concave linear assignment value at its
interior mass vector. At each reference boundary take a strip
of length \(2E\) on each side inside the corresponding arc.
There must be a point with positive density of its reference
label and a winning inequality, since absence would cost \(2E>E\).
The strips are admissible since \(2E=148s<m\).
Using \(\|U_i'\|_\infty\le1\), the two points bound the actual
price difference relative to its reference by \(2E+4E=6E\).
Thus the error of each adjusted contrast is at most \(8E=vb/4\).

Outside the boundary collars the reference winner stays the
unique winner. In each collar the spectator stays strictly below
the better adjacent label. At the two ends of the collar the
original adjacent winner remains strict. The reference contrast's
derivative has magnitude at least \(2v\) at the common boundary
and changes by at most \(4Lb\le v/2\) across the collar.
Its actual derivative gains error at most \(2LE\le v/2\);
this follows from \(E=vb/32\) and \(Lb\le v/8\).
Hence the actual contrast is strictly monotone there and has
exactly one crossing. This shows that the original maximizing
densities are ordinary consecutive arcs in the same cyclic order.

The quartic bound holds for the optimum over same-order consecutive
arcs at **any** interior \(p,q\), independently of (BC1).
In radians their three preferred relative rotation centers are in a
lifted interval of length \(\pi\max_i|p_i-q_i|<\pi\).
The payoff of each label is strictly decreasing with circular
distance to its preferred center. This follows by differentiating
the pairing in one arc variable and using the other arc's strictly
decreasing centered score.

An optimal rotation point lies in the short interval. Indeed for any
point outside, its circular distance to points of the lifted interval
is a concave function there, the minimum of two affine distances.
The sum of its distances to the two endpoints strictly exceeds
the interval length, since the endpoints' shortest geodesic is the
lifted interval. Choose a point inside it whose distances to both
endpoints are smaller. Its ordinary distance function is convex,
so its distance to every center is smaller by the two chord bounds.
Thus the optimal lifted absolute shifts are at most \(\pi\delta\).
The common shift minimizing the positive quadratic obeys this same
bound by the weighted mean identity. Entry into the same-order
consecutive class is needed to apply this estimate to the
unrestricted angular maximum.

In radians the absolute second derivative of the peak-normalized
kernel is at most \((1+2/e)a\). This follows from
\(\sin^2\theta\le2(1-\cos\theta)\) and
\(\max_{z\ge0}ze^{-z}=1/e\).
The fourth derivative of a one-label arc pairing is an endpoint
difference of four such kernel derivatives divided by \(4\pi^2\).
Hence its absolute value is at most \((1+2/e)a/\pi^2\).
Taylor expansion at relative shift zero and minimization of the
quadratic then give (BC2), bounding the three errors by
\(3(1+2/e)a(\pi\delta)^4/(24\pi^2)\) in normalized gain.
The factor \(e^a\) restores the raw gain.

## Consequence at large concentration

For fixed \(m>0\), \(v\to1\), and eventually
\(b=v/(8L)\) and \(\sqrt a\,s\to\sqrt e/(37888\pi)>0\).
The right side of (BC1) therefore has a positive finite limit after
multiplication by \(\sqrt a\).
The [finite-amplitude obstruction on the angular noise scale](THREE_CELL_FULL_ANGULAR_PAIR_LIMIT.md)
shows that a uniform consecutive-pair statement cannot allow
arbitrary multiples of \(a^{-1/2}\).
The coefficient in (BC1) remains small. An integrated radial
comparison still needs enough pairs with widths inside this tolerance,
or a stronger way to use the box deficit without the final price step.


## Exact high-concentration test

At Gaussian correlation \(\rho=199/200\), take two patches in
survival coordinates, \([77/100,39/50]\) and
\([3/4,19/25]\), each of radial mass \(1/100\).
Use \(p=(19/40,11/40,1/4)\) on the first and
\(q=p+2\cdot10^{-12}(1,1,-2)\) on the second.
The single constant width vector on the complement that restores
ordinary balance is strictly interior, as the checker verifies
using exact masses.

The concentrations \(a(t,u)=2\rho\sqrt{tu}/(1-\rho^2)\)
on the ordered patch product are between \(52.0943\) and \(54.7042\).
A directed substitution into (BC1), at \(m=1/5\), gives a width
radius greater than \(7.0497\cdot10^{-12}\).
The actual width difference is \(4.89898\cdot10^{-12}\).
Even allowing the most favorable \(m=1/3\), the older explicit
radius in (ND3) is below \(5.601\cdot10^{-33}\) for these
concentrations. This comparison uses the constituent
\(vh/(8J)\) of the old minimum, which is increasing in \(m\)
and decreasing in the old angular upper parameter \(A\).

The raw pair loss from (BC2) exceeds \(e^a\delta^2/49\)
throughout the product. For the quadratic, each \(c_i/e^a\) is
greater than \(1/(4\pi^2)\) and their sum is at most \(3/(2\pi^2)\),
which first gives \(\delta^2/48\) in normalized gain.
The explicit fourth-order debit is smaller than the difference.
Integrating the two ordered patch products against the Gaussian
radial density gives angular loss greater than \(8\cdot10^{-27}\)
for every ordinary realization of these widths.
The example certifies applicability of the angular result
on an attainable high-concentration class. Its small width
perturbation does not give a new Gaussian optimality interval.

    .venv/bin/python -B research/plurality-stability/check_three_cell_angular_box_cut_rigidity.py

[Directed patch checker](check_three_cell_angular_box_cut_rigidity.py)
