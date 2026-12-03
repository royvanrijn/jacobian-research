# Balance prices for compressed Gaussian winners

Let \(f_i=1_{A_i}\) be any balanced planar three-cell stationary winner
at rate \(r\in(0,1)\). Write \(U_i=T_r f_i\) for its exact scores and
\(\beta\) for its centered balance prices, so that \(A_i\) is the
strict winner of \(U_i-\beta_i\), up to a null set. Pair score
contrasts are nonconstant analytic by injectivity of \(T_r\) and
positivity of the masses.

Let \(W_i\) be another score field for which there exists a balanced
winner with centered prices \(\widetilde\beta\). Suppose
\(\sum_i|W_i-U_i|^2\le\eta^2\) outside an exceptional set of
Gaussian mass at most \(\tau<1/3\). Define
\[
 \Delta_p(\tau)=\Phi^{-1}(p+\tau)-\Phi^{-1}(p),\qquad
 C_r=\frac{r}{\sqrt{2\pi(1-r^2)}}.
\]
Then
\[
 \operatorname{osc}(\widetilde\beta-\beta)
 \le 2\sqrt2\,\eta+2C_r[\Delta_{1/3}(\tau)+\Delta_{2/3}(\tau)].
 \tag{BW1}
\]
In particular, at every exact winner point \(x\) outside the
exceptional set with label \(i\), all the compressed gaps satisfy
\[
 W_j(x)-\widetilde\beta_j-W_i(x)+\widetilde\beta_i
 \le 3\sqrt2\,\eta+2C_r[\Delta_{1/3}(\tau)+\Delta_{2/3}(\tau)].
 \tag{BW2}
\]
The bound forbids individual assigned labels wherever a gap exceeds the bound.

For the proof, \(U_i\) is \(C_r\)-Lipschitz. Its derivative in a unit
direction is \(r/\sqrt{1-r^2}\) times
\(\mathbb E[Z\,1_{A_i}(rx+\sqrt{1-r^2}Y)]\), where \(Z\) is the
standard component of \(Y\) in that direction. Its absolute value
is bounded using \(\mathbb E Z_+=1/\sqrt{2\pi}\). Sort the three
price shifts \(d_i=\widetilde\beta_i-\beta_i\). For either adjacent
gap \(g\), divide the labels into the higher-shift group \(I\) and
lower-shift group \(J\). The exact group contrast
\(H=\max_{i\in I}(U_i-\beta_i)-\max_{j\in J}(U_j-\beta_j)\)
is \(2C_r\)-Lipschitz, with \(\gamma(H\le0)=p=|J|/3\).
Off the exceptional set the compressed adjusted contrast is
at most \(H-g+\sqrt2\,\eta\). Indeed choose a label attaining the
compressed maximum on the high side and a label attaining the
exact maximum on the low side. The two score errors differ by at
most \(\sqrt2\,\eta\). Balance of the compressed winner implies
\(\gamma(H\ge g-\sqrt2\,\eta)\ge1-p-\tau\), while that of the exact
winner gives \(\gamma(H>0)=1-p\). If \(g>\sqrt2\,\eta\), the region
\(0<H<g-\sqrt2\,\eta\) therefore has mass at most \(\tau\).
The open \((g-\sqrt2\,\eta)/(2C_r)\)-enlargement of \(\{H\le0\}\)
is contained in \(\{H<g-\sqrt2\,\eta\}\). Gaussian isoperimetry
now bounds \(g\) by \(\sqrt2\,\eta+2C_r\Delta_p(\tau)\), which
also covers \(g\le\sqrt2\,\eta\). Add the two adjacent bounds to
obtain (BW1). The shift from (BW1) to (BW2) is another
\(\sqrt2\,\eta\) from a pair score error. In particular exact
balance prices are unique after centering for the same exact scores.
[Borell's Gaussian enlargement inequality, Theorem 3.1](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf)
· [The full-plane Gaussian feature estimates](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md)

## Rates and a pointwise Hermite-tail bound

This applies with \(W_i=T_r1_{T_i}+T_{r/\sqrt b}v_i\), using the
full-plane projection at \(b\) from (LW9). The vector tail has the
form \(U-W=T_qZ\), where \(q=r/\sqrt b\), \(\|Z\|_2^2\le10^{-4}L_a\)
on \([a,b]\), and \(Z\) has zero Hermite components through \(N_0\).
Here and below the squared vector norm sums over labels. The
LW9 estimate may be taken with loss at \(a\), because the uniform
score floor used there holds for the whole band. In particular
\(L_a\le1\). These tail bounds continue to hold if the feature basis
parameters are chosen for a band and the feature-space rate is set at
the actual correlation instead of its upper endpoint.

A balanced \(W\)-winner with unique labels almost everywhere
always exists for this \(W\). The dual function
\[
 \min_{\sum_i\beta_i=0}\int\max_i[W_i(x)-\beta_i]\,d\gamma_2(x)
\]
is continuous and coercive, by selecting a label of minimum price and
using that all score means are equal. A pair contrast minus a constant
cannot be identically zero. As in (NS11), \(T_{r/\sqrt b}v_i\) is a
linear combination of polynomials and polynomials times decaying
Gaussians in the three normal coordinates. This follows by completion
of the square in the univariate normal-coordinate convolution and
the Hermite eigenfunction identity in the tangent coordinate. On
generic rays the latter terms decay, and the limits of the reference
\(T_r(1_{T_i}-1_{T_j})\) are different in different sectors. A
nonconstant polynomial would grow on an open set of generic rays.
The contradiction proves the assertion. Thus the dual objective is
differentiable in its prices. At a centered minimum the three winning
masses are equal.

For \(p_0\in(q^2,1)\), every \(R>0\) admits the explicit error
\[
 \sup_{|x|\le R}|(T_qZ)(x)|^2
 \le\|Z\|_2^2
 \frac{(q^2/p_0)^{N_0+1}}{1-q^2/p_0}
 \exp\!\left[\frac{p_0 R^2}{1+p_0}\right]
 \frac{\operatorname{arsinh}(2p_0/(1-p_0^2))}{2p_0}.
 \tag{BW3}
\]
Use Cauchy–Schwarz in the Hermite tail. For the squared degree-\(m\)
evaluation norm \(c_m(x)=\sum_{|\alpha|=m}h_\alpha(x)^2\) in
dimension two, Mehler's formula is
\[
 \sum_m c_m(x) z^m
  =(1-z^2)^{-1}\exp[z|x|^2/(1+z)].
\]
Cauchy's integral formula on \(|z|=p_0\) gives the bound
\(p_0^{-m}\exp[p_0R^2/(1+p_0)]\) times the circular mean of
\(|1-z^2|^{-1}\), since
\(\operatorname{Re}(z/(1+z))\le p_0/(1+p_0)\).
The circular mean is at most
\(\operatorname{arsinh}(2p_0/(1-p_0^2))/(2p_0)\).
In fact the integrand is
\(((1-p_0^2)^2+4p_0^2\sin^2\theta)^{-1/2}\).
Reduce by symmetry to \([0,\pi/2]\), use
\(\sin\theta\ge2\theta/\pi\), and integrate. Sum the remaining geometric
tail above \(N_0\). This avoids the larger diagonal estimate
that places the whole Mehler trace at the auxiliary tilt.

Take \(\tau=e^{-R^2/2}\), the exact Gaussian mass outside the
disk. The following absolute thresholds in (BW2) are verified
with directed arithmetic, using \(\|Z\|_2^2\le10^{-4}\).
Each row is uniform for rates from \(0.9\) through the row's
endpoint using the indicated maximum feature correlation,
since \(r^2/b\le b\) and \(C_r\le C_b\). For the first row the
LW9 parameters for \(b=0.91\) can be used at feature rate
\(0.9\); the same residual verification applies by monotonicity of
its scalar upper bound in the feature rate.

| Maximum feature and score rate | \(N_0\) | \(p_0\) | \(R\) | Margin above which a label is forbidden |
|---:|---:|---:|---:|---:|
| \(0.900\) | \(133\) | \(0.99907\) | \(3.869\) | \(0.0154\) |
| \(0.910\) | \(133\) | \(0.99908\) | \(3.741\) | \(0.0266\) |
| \(0.950\) | \(240\) | \(0.99954\) | \(3.715\) | \(0.0405\) |

[Directed margin checker](check_three_cell_compressed_winner_prices.py)

## Use in a joint assignment test

For a fixed feature center \(v_0\), use the same test with its
balanced score winner-price vector in place of that of \(v\).
If the joint feature uncertainty satisfies \(|v-v_0|\le \zeta\),
add the pointwise upper bound
\(\zeta\sqrt{\sup_{|x|\le R}M_{q^2}(x,x)}\) to \(\eta\).
This follows from Cauchy–Schwarz in the evaluation feature, and
may be reduced by the projected evaluation norm. The resulting
set of possible labels at every point of the disk is directly
available from certified score comparisons at the feature center.
Integrate ordinary linear assignment probes with these restricted
label sets and retain exact balance across the entire plane.
These are conditional domain restrictions for each feature box. The remaining step is to certify exclusions over a full set of continuous candidate heads.


## Adaptive pointwise tests and polynomial scores

The pointwise norm bound allows a simpler and often stronger test.
Set \(E(x)\) to the square root of the right-hand side of (BW3)
with \(R=|x|\). At every exact winner point \(x\) of label \(i\),
\[
 \beta_j-\beta_i
       \ge W_j(x)-W_i(x)-\sqrt2\,E(x).
 \tag{BW4}
\]
Any directed cycle of such comparisons requires the sum of the
right-hand sides to be nonpositive, including the opposite-pair
cycle \(i\to j\to i\). The probe points can be different because
all comparisons use the same price vector. Thus fixed labelled
spatial probes can contradict stationarity without calibrating a
compressed price or taking a worst-case radius norm. For assignment
boxes, a probe is legitimate if the assigned label there has been
certified, or an integrated version can be used on a set of
certified positive mass. Pointwise assertions for a measurable
representative hold almost everywhere. For grid cells, a strict
violation at an interior point propagates to a positive-measure
neighborhood by continuity, without using the representative at
a single point.

One can also obtain adaptive common price bounds from the compressed
group distributions. For arbitrary nominal prices \(\widetilde\beta\)
and a proposed order of shifts \(d=\widetilde\beta-\beta\), let
\(I\) be a high-shift group, \(J=I^c\), and \(g\ge0\) the gap
between the groups. Define \(\widetilde H_I\) as the difference
of their maximum compressed adjusted scores. If
\(\widetilde H_I(x)+g>\sqrt2 E(x)\), the exact winner belongs
to \(I\). Indeed the exact high-minus-low gap is at least the
compressed one plus \(g-\sqrt2 E(x)\). Hence, using
\(Q_p(Y)=\inf\{t:\gamma(Y\le t)\ge p\}\),
\[
 g\le -Q_{|J|/3}(\widetilde H_I-\sqrt2 E).
 \tag{BW5}
\]
With three labels this gives two upper bounds for each of six
possible sort orders, which constrain all pair shifts by the
exact sum of adjacent shifts. It also recovers the part of
(BW1) involving \(\eta\) without global Lipschitz bounds when
group score quantiles are better known. No balance or
uniqueness of the compressed winner is required for (BW4) or (BW5).

For these score tests one can dispense with the ray-adapted
energy space. Take pure polynomial scores
\(W_i=\tfrac13+T_rP_{\le N}(f_i-\tfrac13)\).
Use \(q=r\) in (BW3), and bound the joint squared norm of the
missed \(f_i-\tfrac13\) by \(2/3\), which is exact before
projection for an ordinary balanced partition. The compressed
winner can be balanced even if some of its scores tie on positive
measure. The centered price dual is continuous and coercive as
above, and its finite-dimensional subgradient at a minimum gives
a fractional balanced assignment supported on the maximizing
labels pointwise. One may see the subgradient description by
splitting the plane according to the seven nonempty sets of
maximizing labels. Their possible assigned masses form a compact
convex polytope, whose support function is the directional
derivative of the price dual. Atomlessness supplies an ordinary
balanced assignment with those same masses inside each of the
seven regions. This suffices for (BW1) and (BW2), whose proof
uses only exact tie nullity and the existence of compressed
balanced winners.

| Maximum rate | Pure Hermite degree | \(p_0\) | \(R\) | Verified uniform margin |
|---:|---:|---:|---:|---:|
| \(0.80\) | \(70\) | \(0.99787\) | \(4.599\) | \(0.00046\) |
| \(0.85\) | \(90\) | \(0.99844\) | \(4.450\) | \(0.00109\) |
| \(0.90\) | \(110\) | \(0.99880\) | \(3.966\) | \(0.01055\) |
| \(0.91\) | \(115\) | \(0.99887\) | \(3.838\) | \(0.01850\) |
| \(0.95\) | \(215\) | \(0.99945\) | \(3.863\) | \(0.02330\) |

The preceding ray-adapted table may be extended through \(0.80\)
and \(0.85\) from \(0.775\) by using the reflected score floor
\(c_h\) at lower rate \(0.775\) in the LW9 scalar estimate.
With \(h=0.12\) and \((N_0,J,K)=(100,80,4),(120,108,4)\),
the full-plane energies have relative errors less than \(10^{-4}\)
and yield uniform margins \(0.00064,0.00195\) on the disks of
radii \(4.527,4.315\). The polynomial scores in the table are
more economical for a score-only comparison. They need no
transition to a new relative energy estimate.

## Matched polar-grid benchmark

On the same 727 gauged nonreference panel colorings as the
normalized assignment pilot, the high-degree polynomial score
tests flag 721 at each of \(r=0.80,0.85,0.90,0.95\), both with
the uniform bound (BW2) and with the adaptive bound (BW4).
The six survivors are the repeated cyclic sequences
\((i,j,k,i,j,k)\) on both annuli. Their zero prices also follow
from symmetry. They include the highest-ratio grid coloring;
ordinary angular rearrangement excludes them as global optima.
This agrees with the existing exact-kernel floating-point screen.

The adaptive envelope has a substantial advantage when using
far fewer polynomial features. Each row uses the same spatial
probes in both arms of the benchmark.

| Rate | Degree | Uniform flags / 727 | Pointwise opposite-pair flags / 727 | Smallest positive pair witness |
|---:|---:|---:|---:|---:|
| \(0.90\) | \(38\) | 0 | 685 | \(0.01425\) |
| \(0.90\) | \(50\) | 0 | 718 | \(0.04541\) |
| \(0.95\) | \(80\) | 0 | 661 | \(0.00408\) |
| \(0.95\) | \(100\) | 0 | 718 | \(0.03070\) |

The adaptive price-quantile arm using (BW5) adds no exclusions
on this grid beyond the opposite-pair tests. An initially
apparent gain at \(0.95\) disappeared after calibrating the
cyclic controls at their exact zero price and increasing the
floating-point empirical quantile allowance. Thus an empirical
near-zero quantile slack cannot be used as evidence for excluding
an actual winner. The opposite-pair test only uses the two pointwise score margins.

Replay the floating-point benchmark in the canonical checkout

    OPENBLAS_NUM_THREADS=2 .venv/bin/python research/plurality-stability/three_cell_polynomial_winner_mask_pilot.py

Add `--low-only` for the four low-degree rows. The benchmark concerns
only ordinary panel colorings. Turning it into box exclusions
requires directed interval bounds on the scores of every candidate
head and verified assigned slices or labels on the chosen probes.


### Price-free cuts for unknown assigned masses

There is a spatial counterpart of (BW4) that does not require
pre-identifying a panel's assigned label. For a directed label
cycle \(i_l\to i_{l+1}\) and measurable test panels \(C_l\) of
positive Gaussian mass, suppose directed lower bounds \(c_l\)
satisfy
\[
 c_l\le \inf_{x\in C_l}
      (W_{i_{l+1}}(x)-W_{i_l}(x)-\sqrt2 E(x)),
 \qquad \sum_l c_l>0.
\]
Use essential infima if necessary. Then at least one of the
masses \(m_{C_l,i_l}=\gamma(C_l\cap A_{i_l})\) vanishes,
as otherwise (BW4) would give all \(c_l\) as simultaneous
lower bounds on the cyclic price differences. In particular
the unknown assigned masses satisfy the valid linear row
\[
                  \sum_l \frac{m_{C_l,i_l}}{\gamma(C_l)}
                                  \le \#\{l\}-1.
 \tag{BW6}
\]
The remaining terms are each at most one. For an opposite-pair
cycle this is an incompatibility row requiring only two spatial
panels. The same row holds across a head box if the score
enclosures and joint residual bound are uniform across that
box. It uses precisely the assigned masses already carried by
the spatial relaxation. It does not impose a new assignment
model or depend on a calibrated balance price. No numerical
head-box replay of these rows has yet been performed.

## Joint tail charges around a label cycle

For pure Hermite scores, the omitted label functions
\(e_i=P_{>N}f_i\) have a known Gram matrix. Let \(C\) have entries
\(C_{\alpha i}=\langle h_\alpha,f_i\rangle\) for the normalized
Hermites through degree \(N\), including the constant. Then
\[
 G_{ij}=\langle e_i,e_j\rangle
       =\left(\tfrac13 I_3-C^{\mathsf T}C\right)_{ij},
 \qquad G\mathbf 1=0.                                           \tag{BW7}
\]
This follows from \(f_if_j=0\) for distinct labels and balance.
In particular the remaining energy in a contrast \(d\) is
\(d^{\mathsf T}Gd\).

Write \(k_{r,x}=P_{>N}M_r(x,\cdot)\) for the omitted Mehler
evaluation vector, so the exact score error at \(x\) is
\(\langle k_{r,x},e_i\rangle\).
Fix a directed cycle with pair contrasts \(d_\ell\) and
probe points \(x_\ell\), where \(d_\ell=\mathbf e_{j_\ell}-\mathbf e_{i_\ell}\)
for the comparison \(i_\ell\to j_\ell\). The vectors \(d_\ell\)
sum to zero. Set \(R_i=\sum_\ell d_{\ell i} k_{r,x_\ell}\) and
\(K_{ij}=\langle R_i,R_j\rangle\).
Both \(G\) and \(K\) act on the two-dimensional centered label
plane. The representations use
\[
 \langle k_{r,x},k_{r,y}\rangle
    = M_{r^2}(x,y)-\sum_{m=0}^N r^{2m}
                     \sum_{|\alpha|=m}h_\alpha(x)h_\alpha(y).
\]
Thus the full signed cycle error has the bound
\[
 \left|\sum_i\langle e_i,R_i\rangle\right|
 \le \operatorname{tr}\sqrt{G^{1/2}KG^{1/2}}
 = \sqrt{\operatorname{tr}(GK)+2\sqrt{\det_H G\det_H K}}.        \tag{BW8}
\]
To prove it, let \(E\) and \(R\) be the two operators from the label
plane to \(L^2(\gamma_2)\) with the indicated columns in an
orthonormal centered label basis. Write their polar factorizations
as \(E=S G^{1/2}\), \(R=T K^{1/2}\), where the partial isometries
have operator norm at most one. Taking the trace of \(E^{\!*}R\)
bounds the absolute error by the trace norm of \(K^{1/2}G^{1/2}\).
The last expression in (BW8) follows from the trace and determinant
of the positive two-by-two matrix \(G^{1/2}KG^{1/2}\).
The proof covers singular matrices.

For an opposite pair with contrast \(d\) the bound reduces to
\[
 \sqrt{d^{\mathsf T}Gd}\ \|k_{r,x}-k_{r,y}\|_2 .                \tag{BW9}
\]
In particular it vanishes when the probe points coincide. A cheap
bound on the difference of the two tail sections uses (BW3) and
a derivative tail. In dimension two, with the same \(p_0,R\)
as in (BW3), put
\[
 H(p_0,R)=\exp[p_0R^2/(1+p_0)]
          \frac{\operatorname{arsinh}(2p_0/(1-p_0^2))}{2p_0},
 \qquad a=r^2/p_0<1 .
\]
For \(x,y\in B_R\),
\[
 \|k_{r,x}-k_{r,y}\|_2^2
 \le |x-y|^2\,r^2 H(p_0,R)\,
      \frac{a^N[(N+1)-Na]}{(1-a)^2}.                            \tag{BW10}
\]
In a unit direction, rotate that direction to the first coordinate.
The squared derivative evaluation sum in degree \(m\) is at most
\(m\,c_{m-1}(x)\) because
\(\partial_1 h_\alpha=\sqrt{\alpha_1}h_{\alpha-\mathbf e_1}\).
Apply the contour bound from (BW3) and sum over \(m>N\).
The segment from \(x\) to \(y\) lies in \(B_R\), so the derivative
norm bound applies on the whole segment.

A directed lower bound on the projected cycle sum minus (BW8)
over all probe points in the corresponding panels gives (BW6).
The Gram bound retains the cancellation of the different tail
sections. Alternatively (BW10) enlarges the charge computed at
fixed panel centers to the entire panel product.


## Pair-winner constraints for unknown panel masses

Let \(c=P_{\le N}(f_j-f_i)\), \(M=\sqrt{2/3}\),
\(k=P_{\le N}[M_r(x,\cdot)-M_r(y,\cdot)]\), and
\(t=\|k_{r,x}-k_{r,y}\|_2\). Suppose panels \(C,D\) lie within
radii \(R_C,R_D\) about \(x,y\), respectively. Define
\[
 u=\frac{\gamma(C\cap A_i)}{\gamma(C)},\qquad
 v=\frac{\gamma(D\cap A_j)}{\gamma(D)},\qquad
 \delta=2C_r(R_C+R_D).
\]
If both \(u,v\) are positive, the two distinct labels win at
almost every point of the corresponding assigned slices.
Their pair score contrast is \(2C_r\)-Lipschitz. Subtract the
two winner inequalities to eliminate prices and apply (BW9).
This gives
\[
 q(c)=\langle c,k\rangle-t\sqrt{M^2-\|c\|^2}-\delta\le0.       \tag{BW11}
\]
If one mass vanishes, \(u+v\le1\). Consequently every
stationary winner satisfies
\[
 q(c)+U(u+v-2)\le0,\qquad
 U=\min(2,M\|k\|).                                            \tag{BW12}
\]
Indeed \(q(c)\le M\|k\|\), and also \(q(c)\le2\) by (BW9) and the
range of the exact contrast. To represent (BW12) by a
second-order cone, replace the square root by a variable
\(z\ge0\) with \(\|(c,z)\|\le M\). This couples the same head and
assigned masses throughout a spatial relaxation. It can also
be used in the test (B17), where it restricts the local assignment
support of actual maximizing competitors. Retain the full head
and its consistency with the core transfer variables when applying
this cut. For a correlation band
one may take interval upper bounds for \(t,\delta\) and enclose
the projected evaluation \(k\) uniformly.

A tighter formulation convexifies the whole disjunction. When
\(k\ne0\), write \(c=\alpha k/\|k\|+b\) with \(b\perp k\).
Introduce \(\theta\in[0,1]\), two real parallel components
\(\alpha_0,\alpha_1\) and three nonnegative variables \(s_0,s_1,z_1\).
The convex hull of precisely the pair disjunction on the common
head ball is given by
\[
\begin{gathered}
 0\le u,v\le1,\qquad \theta\ge u+v-1,\qquad
 \alpha_0+\alpha_1=\alpha,\qquad s_0+s_1\ge\|b\|,\\
 \|(\alpha_0,s_0)\|\le M(1-\theta),\qquad
 \|(\alpha_1,s_1,z_1)\|\le M\theta,\qquad
 \|k\|\alpha_1-tz_1\le\delta\theta .                           \tag{BW13}
\end{gathered}
\]
The two branches consist of the full head ball times the
two mass axes, and the head ball restricted by (BW11) times
the unit mass square. Convexifying the axes gives the triangle
\(u+v\le1\). For weight \(\theta\) in the second branch, the
weighted sum of the mass triangle and square is exactly the unit
square restricted by \(u+v\le1+\theta\). One explicit splitting
assigns \((u-\theta)_+,(v-\theta)_+\) to the scaled triangle and
the remaining masses to the scaled square. The perpendicular
head component can be split into collinear pieces of lengths at
most \(s_0,s_1\). The two cones therefore give precisely the
weighted sum of the two head sets. A finite set of such cuts
still leaves the continuous moment cover required by (B17).

[The compact-core comparison, B17](POSITIVE_CORRELATION_CONTINUATION.md#a-finite-test-for-distant-competitors-on-a-correlation-band)

## Directed replay and stability under perturbations

Write \(F_{ij,r,A}=T_r(1_{A_j}-1_{A_i})\). An opposite-pair
witness bounds \(F_{ij,r,A}(x)-F_{ij,r,A}(y)\) strictly below
by a positive number, with \(x,y\) inside the grid panels of
labels \(i,j\), respectively. Gaussian continuity then excludes
the coloring as a stationary winner. The checker uses (BW9)
with the exact contrast Gram factor
\(2/3-\|P_{\le N}(1_{A_j}-1_{A_i})\|^2\).
It computes all panel moments by separating radial incomplete
Gamma integrals from angular monomial integrals. The norm of
the difference of the two tail sections is obtained by
subtracting the finite Hermite head from the three exact
Mehler products.

The replay enumerates all \(34{,}650\) balanced colorings of the
twelve equal-mass panels. It takes one representative per orbit
under common rotations and reflections of the six angular sectors
and simultaneous label permutations. There are \(543\) orbits.
Apart from the regular simplex and the repeated six-sector alternating
coloring, every orbit is excluded by a directed witness. The
least margins exceed \(0.0097908\) at \(r=9/10\), degree \(24\),
and \(0.0060682\) at \(r=19/20\), degree \(48\). The latter replay
uses one additional pair of rational polar probe positions inside
the inner annulus. Its normal distances from panel sides exceed
\(1/2000\).

The same witness excludes every stationary balanced partition
\(A'\) satisfying
\[
 |r-r_0|\le1/50000,\qquad
 \gamma_2\{A'\ne A\}\le1/(3\cdot10^9),                         \tag{BW14}
\]
when its directed margin at \(r_0\) exceeds \(1/200\).
Each witness probe ball of radius \(a=1/2000\) is contained in its
grid panel and has mass at least
\(\tfrac12 a^2e^{-(17/5+a)^2/2}>1/(3\cdot10^9)\).
Thus each ball contains a positive mass of its original label
under \(A'\). Points of that label where the winner equations
hold can be used instead of the two probes.

For the score charges, write \(d=1-r^2\), \(h=1_{A_j}-1_{A_i}\)
and \(R=17/5\). For \(|h|\le1\) the conditional Gaussian density
gives
\[
 \|\nabla_x T_rh\|_\infty\le \frac{r}{\sqrt d}\sqrt{\frac2\pi},
 \qquad
 |\partial_r T_r h(x)|\le \frac{|x|}{\sqrt d}\sqrt{\frac2\pi}
                       +\frac{4r}{d\,\mathrm e}.
\]
The second expression follows by differentiating the density
of \(r x+\sqrt d\,Y\) and bounding the two terms by
\(\mathbb E|Y_1|=\sqrt{2/\pi}\) and
\(\mathbb E||Y|^2-2|=4/\mathrm e\).
Completing the square gives
\(\sup_z M_r(x,z)=e^{|x|^2/2}/d\).
Changing the labels on a set of Gaussian mass \(\tau\) changes
the contrast at each probe by at most \(2\tau e^{R^2/2}/d\).
Change the rate at the fixed probes first, change the labels
at the new rate second, and move the two probe points last.
The sum of the three charges is less than \(1/200\) for the
parameters of (BW14), using \(r\le951/1000\) throughout.
This keeps the opposite-pair gap positive when evaluated
at actual assigned winner points.

The repeated six-sector alternating control has a uniform direct
exclusion throughout \(899/1000\le r\le951/1000\).
On every circular slice its three first harmonics vanish.
Reference simplex slices each have first harmonic of modulus
\(\sin(\pi/3)/\pi\). For two physical radii \(s,t\) the angular
kernel is \(e^{a\cos\theta}\), \(a=rst/(1-r^2)\).
Extract \(a e^{-a}\cos\theta\). The derivative in \(\cos\theta\)
of the remaining kernel is nonnegative, so circular rearrangement
gives a nonnegative remaining advantage for the simplex.
For both \(s,t\) in \([1/4,1/2]\), one has \(1/4<a<5/2\),
Gaussian radial mass greater than \(1/12\) per radius, and the
radial density factor in the joint kernel exceeds \(e^{-5/2}\).
The total first-harmonic gain on this product is greater than
\(e^{-5}/2880>1/500000\).
Changing labels on a set of Gaussian mass at most \(\tau\)
changes stability by at most \(2\tau\), since disagreement in the
agreement indicator requires at least one of the two Gaussian
endpoints to change label. The same label-distance radius in
(BW14) therefore also excludes all partitions near this control
from global optimality.

Thus on each of the two bands in (BW14), any actual global
maximizer within the stated distance of a grid coloring must be
near a simplex coloring. The admissible neighborhoods leave
ordinary partitions at larger distances from all grid colorings
unexamined.

[Directed checker](check_three_cell_joint_winner_cycles.py) · [Exact witnesses](three_cell_joint_winner_cycles_verification.json.xz)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_joint_winner_cycles.py
~~~
