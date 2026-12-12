# A unique balanced center at an intermediate Gaussian scale

At a worst violation of three-cell optimality, three nearby
Gaussian windows cannot each see all labels in equal proportions.
This holds for the **single balanced target**, even if the three
inverse branches do not cover a common triangle. The window has
standard deviation \(\sqrt{8/5}\) times the conditional noise.
The result at this width is stronger than a degree count. The [posterior rank theorem](THREE_CELL_PREDICTOR_MASSES.md#uniform-rank-of-the-winner-scores)
transfers the count to the actual winner scores on the smaller
disk under its boundary and degree hypotheses.

## Statement and scope

Write \(r=\cos\theta\ge .899,\ r<1,\ \sigma=\sin\theta,\)
\(\lambda=\sigma/r\). Let \(A\) be any ordinary partition of
the plane into three labels and let \(W_A=2N_A(\theta)-N_A(2\theta)\)
be its two-step triangle slack as in
[RR8–RR12](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
Set
\[
 s=\sqrt{8/5}\,\sigma,\qquad
 H_i(x)=\Pr\{rx+sZ\in A_i\},\quad Z\sim\gamma_2,\qquad
 v=(1/3,1/3,1/3).
\]
On the closed disk \(|x|\le1/10\), suppose only
\(W_A\le .0601\lambda^2\). Then

* \(H(x)=v\) has at most two solutions. Any two are more than
  \(1.55s/r\) apart.
* At every point with \(\|H(x)-v\|_1/2\le 1/40000\),
  \[
                 \min_{|u|=1}|(s/r)DH(x)u|>.01.                 \tag{BC1}
  \]
  The output norm here is Euclidean in the three label coordinates.
* If the boundary avoids that closed target neighborhood and
  the degree at \(v\) is one, **every** target in the neighborhood
  has exactly one preimage in the disk. Its inverse is
  \(100s/r\)-Lipschitz. Indeed the signed count of at most two
  regular preimages at \(v\) can be one only for a single
  positive preimage. Compactness and (BC1) make the count locally
  constant throughout the target neighborhood. Integrate the
  inverse derivative along segments there.

All hypotheses in the last assertion hold for a worst witness
[RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
with \(\theta\le 10^{-48}\). This includes a witness to an
equality-only failure. The first two conclusions apply at **every**
worst rate in the open gap, without assuming the boundary condition.
No ordinary balancing condition on \(A\) is needed in the first
two conclusions.

For the automatic hypotheses, RR9 and RR12 give the slack bound.
Repeat the [boundary argument for RR17](THREE_CELL_RANK_ROUNDING.md#entry-to-the-degree-test)
on \(|x|=.1\). The least reference score has gap at least
\(\sqrt3|x|/2\) to the largest. Throughout \(B_{.01}(rx)\) this
gap exceeds \(.07\) at these angles. [LR1](THREE_CELL_REGRET_PHASE_CLEARING_AND_CUTS.md)
excludes that label there, since \(\ell<10^{-14}\) and
\(3R\le1.5\cdot10^{-7}\). Its entry in \(H\) is at most
\(\exp(-.01^2/(2s^2))<.05\), so the same straight homotopy to
the exponential reference scores works. In particular with the
centered prices of RR17 even \(v+\beta\) belongs to this target
neighborhood. This gives one adjusted tie for \(H-\beta\), with
no assertion that \(A\) maximizes these enlarged-window scores.

## From a center to a prediction inequality

At a receiver \(y\) take the labels at
\(ry+\sigma Z,y,ry-\sigma Z\). Let \(w(y)\) be the conditional
expectation of the sum of the two consecutive discrete distances
less the distance between the outside labels. Thus \(w\ge0\)
and \(\int w\,d\gamma_2=W_A\).
For a proposed center \(x\) average receivers with law
\(N(x,a^2\lambda^2 I)\), \(a^2=3/5\). Define its charge
\[
 Q_x=a^2\,\mathbb E_U w(x+a\lambda U),\qquad U\sim\gamma_2.
\]
Use the **same** nearby partition
\(f_i(z)=1_{A_i}(rx+sz)\) for both outside observations.
Their standardized inputs are \(bU\pm\sqrt{1-b^2}Z\), where
\(b^2=3/8\), of mutual correlation \(c=-1/4\). The middle label
is a single function \(g(U)\), written as a unit coordinate vector.
Consequently
\[
 Q_x=a^2\left[1+S_c(f)-2\mathbb E\,g(U)\cdot T_b f(U)\right].
                                                               \tag{BC2}
\]
The following bound allows **any** such predictor. For now suppose
\(H(x)=v\). Write \(m_i=\mathbb E Z f_i(Z)\) and let \(W_{ij}\)
be the Hermite weight in degree \(j\) of label \(i\) of \(f\).

Use \(l=.41\), and bound the maximum score by
\(l+\sum_i(T_b f_i-l)_+\). For each label separately choose
\(0\le t<b^2\) and set \(R^2=(b^2-t)/(1-t)\).
Reveal \(V\) completely and \(X\) at correlation \(R\), where
\(V,X\) are independent standard Gaussians and the input to \(f\)
is \(\sqrt t V+\sqrt{1-t}X\). If the noisy observation is \(Y\),
then \((\sqrt t V+\sqrt{1-t}R Y)/b\) has the original observation
law and correlation \(b\) with the input. Jensen and the binary
[Borell inequality as stated in Mossel–Neeman, Theorem 1.1](https://arxiv.org/pdf/1210.4126)
give
\[
 \mathbb E(T_b f_i-l)_+
 \le \mathbb E L_R(T_{\sqrt t} f_i(V)),\qquad
 L_R(p)=\mathbb E\left(\Phi\left(
       \frac{\Phi^{-1}(p)+RY_1}{\sqrt{1-R^2}}\right)-l\right)_+ .
                                                               \tag{BC3}
\]
Indeed conditional on \(V\), the positive part expectation is
the best joint hit probability with a set in \(Y\) less \(l\)
times that set's mass. For every fixed mass the two-set theorem
upper bounds it by parallel halfspaces since \(0<R<1\). Optimizing
the second halfspace gives the stated expression.

With \(z=\Phi^{-1}(p),\,h=\Phi^{-1}(l)\), differentiation gives
\(L'_R(p)=\Phi((\sqrt{1-R^2}z-h)/R)\). Taking the maximum of
the density ratio in the second derivative gives
\[
 \tfrac12 L_R''(p)\le K=
 \frac{\sqrt{1-R^2}}{2R}\exp\left(\frac{h^2}{2(1-2R^2)}\right)
\]
because \(R^2\le3/8\). Taylor at \(1/3\), followed by expectation,
therefore bounds (BC3) by \(L_R(1/3)+K\sum_{j\ge1}t^jW_{ij}\).
There is no need to realize several reveals at once. Each bounds
a term of the same (BC2).

Subtract the negative-rate agreement in the cost. The resulting
coefficients are \(C_j=2Kt^j-(-1/4)^j\). Odd degrees from three
on have coefficient at most \(C_3\). For the seven choices
\(1000t\in\{0,110,140,160,190,220,256\}\), all positive even
degrees have coefficient at most \(D=\max(0,C_2)\). For
\(t\le .16\) use \(2Kt^2<1/16,\ t<1/4\), and otherwise
\(C_2>2Kt^4\), checked below. Since \(f_i\) is an indicator,
\[
 \sum_{j\ge1} W_{ij}=2/9,\qquad
 \sum_{j\ {\rm odd}} W_{ij}
 =\tfrac12\left(\tfrac13-\mathbb E f_i(Z)f_i(-Z)\right)\le1/6.
\]
Thus at least \(1/18\) is even. With \(E=\max(C_3,D)\) put
\[
 A_t=2L_R(1/3)+D/18+E/6,\qquad B_t=C_1-E,\qquad
 L(w)=\min_t(A_t+B_t w).
\]
All \(B_t\) are positive. We obtain
\[
 Q_x\ \ge\ \frac35\left[\frac43-2l-\sum_i L(|m_i|^2)\right].
                                                               \tag{BC4}
\]
In particular \(\sum_i|m_i|^2\le9/(8\pi)\) by the planar
support calculation in [RR13](THREE_CELL_RANK_ROUNDING.md#the-score-area-and-its-multiplicity).
Taking a common line in (BC4) gives \(Q_x>.02081\) at every
balanced center. Allowing different lines is important at a
singular center, where the three squared lengths can differ greatly.

## The joint restriction at two centers

Suppose \(H(x)=H(x')=v\). Take the first axis towards \(x'\)
and let \(d=r|x-x'|/s>0\). Write \(m_i=(X_i,Y_i)\).
The very same label sets defining \(f\) have probabilities \(1/3\)
for **both** \(N(0,I)\) and \(N((d,0),I)\).
All lengths are at most \(C=\phi(\Phi^{-1}(1/3))\) by the
one-dimensional halfspace bound, and both signed coordinates
sum to zero.

For small \(d\) a useful consequence is
\[
 X_i^2\le 2\phi(0)(C-|Y_i|)
                   \left(1-\frac{d^2}{e^{d^2}-1}\right).          \tag{BC5}
\]
Indeed let \(p(z)\) be the conditional probability of the label
given the first coordinate \(z\). Its fluctuation is orthogonal
to \(\exp(dz-d^2/2)-1\). Project the first coordinate off this
function and apply Cauchy–Schwarz. Also
\(|Y_i|\le\mathbb E I(p(Z_1))\), where \(I=\phi\circ\Phi^{-1}\)
has second derivative \(-1/I\le-1/\phi(0)\). This bounds the
variance of \(p\) by \(2\phi(0)(C-|Y_i|)\). The last factor in
(BC5) is increasing in \(d\).

For larger distances, the following support bound needs only the
**upper** endpoint \(D_0\ge d\). Set \(p=1/3\) for \(X_i\ge0\),
or take the complement and \(p=2/3\) for \(X_i<0\). Reflect the
vertical coordinate as needed. For any \(B>0,\ \eta\ge0,\ k\in\mathbb R\),
\[
 |X_i|+B|Y_i|\le kp+\mathbb E
 \left(Z_1+BZ_2-k-\eta(e^{D_0 Z_1-D_0^2/2}-1)\right)_+ .          \tag{BC6}
\]
Using \(D_0\) in place of \(d\) requires a monotonicity argument.
The original set need not have mass at most \(p\) at \(D_0\).

To prove the assertion, first maximize the indicated linear
moment at mass \(p\) under both shifts 0 and \(d\).
For a multiplier \(u\ge0\), threshold
\(Z_1+BZ_2-u(e^{dZ_1-d^2/2}-1)\) to have mass \(p\) at zero.
This threshold is unique and continuous in \(u\) by the independent
normal term \(BZ_2\). The shifted mass starts above \(p\) and ends
below \(p\). Indeed after dividing by \(u\), the limiting rule
selects a lower halfline in \(Z_1\) by continuity of its limiting
quantile. Choose a positive \(u\) giving equality. The threshold
set maximizes the moment under the two constraints by integrating
the threshold inequality.

For each fixed second coordinate this set is a bounded interval
or empty. More importantly its **conditional** mass given \(Z_1=z\)
is an increasing then decreasing smooth function \(P(z)\), tending
to zero at both ends. This follows by composing the normal CDF
with a strictly concave function of \(z\) with one maximum.
Its mass \(M(v)=\int P(z)\phi(z-v)\,dz\) under shift \(v\)
is also unimodal. In \(M'(v)=\int P'(z)\phi(z-v)\,dz\), increasing
\(v\) reweights by a strictly increasing likelihood ratio. Once
the derivative is nonpositive it stays negative, by comparing the
ratio on the two sides of the mode of \(P\).
As \(M(0)=M(d)\), it follows that \(M(D_0)\le p\).
Integrating the positive part in (BC6) against this particular
optimizer now proves (BC6) for the original moment too.

## Packing and the rank bound

Completing a Gaussian square gives
\[
 Q_x=\lambda^{-2}\int w(y)
 \exp\left(\frac{|x|^2}{2(1-a^2\lambda^2)}
 -\frac{1-a^2\lambda^2}{2a^2\lambda^2}
       \left|y-\frac{x}{1-a^2\lambda^2}\right|^2\right)d\gamma_2(y).
\]
Since \(|x|\le .1,\ r\ge .899\), each \(Q_x<.0605\).
For \(n=2,3\) centers of minimum scaled separation at least \(d_0\),
\[
 \sum_x Q_x < .0605\max_{0\le z\le d_0/2}
 \left[e^{-4z^2/3}+(n-1)e^{-4(d_0-z)^2/3}\right].                \tag{BC7}
\]
Indeed measure distance from \((1-a^2\lambda^2)y\) to the nearest
center in units \(s/r\). The exponent coefficient becomes
\(4/[3(1-a^2\lambda^2)]\ge4/3\). If the nearest distance
exceeds \(d_0/2\), use the common bound at the right endpoint.
This step charges a **single** nonnegative measure \(w\,d\gamma_2\).

The [directed check](check_three_cell_balanced_centers.py) proves
the following strict comparisons. For a closest pair, let \(q\)
be the common lower bound (BC4) under the two-center restrictions
and \(P_n\) the upper bound (BC7), using the lower separation
endpoint.

| Scaled distance of the closest pair | Quantity exceeding \(1/1500\) |
| --- | --- |
| \(0<d\le1.55\) | \(2q-P_2\) |
| \(1.55\le d\le1.90\) | \(2q+q_*-P_3\) |
| \(d\ge1.90\) | \(3q_*-P_3\) |

Here \(q_*>.02081\) is the common-line bound for any center.
This excludes a close pair and then every triple.

For the rank assertion the same calculation with
\(|X_i|\le .016\) for every label gives \(Q_x>.0607\).
For masses within total variation \(1/40000\) of balance,
repair \(f\) to exact balance by reassigning this much Gaussian
mass or less. Each projected centroid changes by at most
\(1/200\) by Cauchy–Schwarz. If (BC1) failed, use the bad
direction as first axis. Differentiating the Gaussian density
gives \(m_i=(s/r)\nabla H_i(x)\), so the repaired horizontal
magnitudes are at most \(.015\).
Keeping \(g\) fixed, the right side of (BC2) changes by at most
\(4a^2/40000=.00006\) since each outside label changes with
probability at most \(1/40000\). The repaired expression exceeds
\(.0607\), contradicting \(Q_x<.0605\). No regularity of the
actual boundaries was used.

## Replaying the finite bounds

Run from the root with the repository environment.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_balanced_centers.py
```

* Arb evaluates \(L_R(p)=J_R(p,q)-lq\) at \(p=1/3\), where
  \(q=\Phi((z-\sqrt{1-R^2}h)/R)\). For \(J_R\) use the
  product \(pq\) plus the integral of the bivariate density at
  the two quantiles over correlations from 0 to \(R\).
  This follows by differentiating the density in correlation,
  which gives its mixed spatial derivative. Round both line
  coefficients up in units \(10^{-7}\).
* For (BC6) floating point proposes prices only. After rounding
  to multiples of \(10^{-4}\), use the tangent to the concave
  first-coordinate score at the midpoint of each interval of length
  \(1/20\) on \([-9,9]\). Integrating the positive part in the
  second coordinate gives \(z\Phi(z/B)+B\phi(z/B)\), increasing
  and convex in the tangent value \(z\). Integrate its endpoint
  chord against the exact Gaussian mass and first moment. Outside
  the panels dominate by \(|Z_1|+8+4|Z_2|\).
* By closure the vertical magnitudes are \(j+k,j,k\) with \(j\ge k\).
  Mesh \(j,k\) downwards in units \(.001\) through \(C\).
  Evaluate horizontal caps at the lower endpoints and vertical
  squares at the upper endpoints, using \(C<.36361\). All horizontal
  caps decrease with the vertical magnitude. For each sign pattern
  one horizontal magnitude is the sum of the others. If its cap
  after enforcing that sum is \(u\), and the larger remaining
  cap clipped to \(u\) is \(v'\), the sum of horizontal squares
  is at most \(u^2+v'^2+(u-v')^2\). Indeed at fixed sum concentrate
  on the larger cap first, and this upper bound increases with
  the sum. Every coordinate is also bounded by its own cap clipped
  to \(u\). Use the smaller of the separate-line and common-line
  total costs on each box. All array operations on these bounds
  use integer arithmetic. Coordinates are in units \(10^{-5}\)
  and costs in units \(10^{-17}\), with numerators below
  \(10^{18}\). Round the exponentials in (BC7) outwards on
  1000 intervals using monotonicity of the two terms separately.
  Decimal displays play no role in the comparisons.

The check establishes internal numerical bounds for these
inequalities. It is not an independent replay or a proof of
global optimality.
BC1 alone does not control pairs disappearing during a change
of variance. For the common-direction comparison and the
central junction application see
[PM8–PM12](THREE_CELL_PREDICTOR_MASSES.md#uniform-rank-of-the-winner-scores).
