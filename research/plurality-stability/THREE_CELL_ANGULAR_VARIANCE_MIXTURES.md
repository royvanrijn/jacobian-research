# Mixing angular variance estimates across different radial comparisons

**AVM2.** For every \(d\ge2\) and \(0<r\le9031/10000=.9031\),
the regular simplex cylinder uniquely maximizes balanced three-cell
Gaussian noise stability up to orthogonal maps, permutations and null
sets. The balanced low-influence voting bound follows at each fixed rate.

Use the notation and initial exclusions of
[MS1–MS4](THREE_CELL_D900_STOPPING.md). In particular \(G(r)\) is
the gain of a balanced planar partition over the tripod, \(X_r\) is
the upper bound from separately centered arcs of the same widths,
\(a=.9025\), and \(B=|\beta_1|\) uses the first physical probe.
Keep the labeling \(\beta_1=(x,y-x,-y)\) decreasing and
\(\beta_2=(u,v-u,-v)\) in this same order. We use the residual
region of MS1, including its two conditional strips.

## A common residual for the angular tests

**AVM1.** On this region
\[
             X_a\le-.0255B^2\qquad\text{or}\qquad X_a\le-.000042 .
                                                               \tag{1}
\]
The following inequality gives a way to reuse prices even when their
radial quadratic bounds have different coefficients and schedules.

Take any finite collection of single prices at the same rate with the
ordinary [RP4 angular completion](THREE_CELL_RADIAL_ANGULAR_PRICES.md#angular-variance-prices-with-shared-widths).
Index the direct sum by label \(i\), frequency \(m\ge1\) and polar
degree \(n\ge m\) of the same parity. Use the union of all tested
indices. With \(d_0=1-a^2\), the squared seminorm is
\[
 \|g\|^2=\sum_{i,m,n}
 \frac{d_0(2a)^n\Gamma(1+n/2)^2\,2^{1-n}\binom n{(n-m)/2}}
      {n!(m\pi)^2}
 \operatorname{Var}_{\Gamma(1+n/2,d_0)}(g_{imn}),
\]
using shape and scale. Set \(h_{imn}(q)=\sin(m\pi p_i(q))\)
for width fractions at radius \(\sqrt{2q}\). Let \(\psi_j\) be
the step probes of price \(j\), with zeros on omitted indices,
including degrees above its own polar cutoff. Sort its first-moment
coefficients increasingly, applying that permutation to all label
data of the price.

Write \(P_j=C_j+\eta_j\cdot\beta_1+\tau_j B^2\) for the resulting
bound. Completing the square in RP4 gives
\(X_a\le P_j-\|h-\psi_j\|^2\). On omitted indices this simply
retains a variance previously discarded. All the radial and remaining
pointwise estimates of price \(j\) are applied to the other terms
exactly as in its individual proof. For nonnegative \(t_j\) summing
to one, put \(\bar\psi=\sum_jt_j\psi_j\). Averaging gives
\[
 X_a\le\sum_jt_j P_j
  -\sum_{j<k}t_jt_k\|\psi_j-\psi_k\|^2-\|h-\bar\psi\|^2 .       \tag{2}
\]
Thus we can subtract a computable constant without certifying a
Gram inequality for an interpolated radial schedule. This argument
requires that each price still has the indicated residual available.
It does not authorize reusing variance already spent in another test.

Start with the 19 single prices of [WC1](THREE_CELL_D900_WEIGHTED.md)
at \(a\). Add the following seven. Indices start at zero in the
right bank. Multiply the balance, moment and angular integers by
the factor and round to nearest with ties to even. Scale the rational
radial test exactly. Keep the resolution, schedule, tail and \(\tau\).
Recompute each upper intercept with the directed continuum price
test of [the exterior comparison](THREE_CELL_D900_EXTERIOR_0890.md).

| Index | Factor | Upper intercept in units of \(10^{-12}\) |
|---:|---:|---:|
| 10 | 4/5 | 151419694 |
| 8 | 3/4 | 182051038 |
| 7 | 3/4 | 133733029 |
| 10 | 7/10 | 116897066 |
| 9 | 3/4 | 135369715 |
| 8 | 13/20 | 137623937 |
| 10 | 13/20 | 101097386 |

For every pair take \(t=k/10\), \(1\le k\le9\), discarding the
last square of (2). The step arrays have denominator \(2^{24}\)
on a common grid. Compute the variance distances by incomplete gamma
integrals rounded down to multiples of \(10^{-13}\), using zero as a
lower bound if needed. The checker sets the radial tests to zero
**only in the distance calculation**. This gives 2,951 single prices
including the original 26. Also allow the 29 joint prices from
[CT1](THREE_CELL_D900_CONTACT_9025.md) in all six simultaneous
label orders.

Use the MS1 integer subdivision with inner cutoff .012. A floating
nomination must pass one alternative in (1) at every vertex of the
box, with the same price and alternative throughout. Each penalized
price is convex, since the quadratic part remains positive
semidefinite. The extra MS1 baseline test is retained. The replay
gave 43 inner, 803 exterior, 269 single and 11,852 joint leaves.
On the inner leaves convexity gives \(B\le.012\), where the first
two CT1 bounds have reserves .0277 and .0327 for \(B>0\).
At zero use [IB92](THREE_CELL_D900_INNER_0920.md).

## Propagating the two alternatives

Use \(b=.9031\). Retain \(s(r)=\sqrt{1-r^2}/r\), \(s_i=s(r_i)\),
\(\lambda=(s_0-s(r))/(s_0-s_4)\) and the terminal energy \(E\)
of MS3. At \(r_4=.9165\), with the same centered degree-68 Gram
\(M\), finite energy matrix \(H\) through angular frequency 64
and padded probe \(v\), directed positive pivots give
\[
 .93M-MHM+.621(Mv)(Mv)^{\mathsf T}\succ0 .
\]
The reciprocal tail costs less than \(.0002E\), so the terminal
bound is \(.621B^2-.0698E\). The MS3 comparison of the four rows
with the terminal weight and integrated charge \(C<.03017\) is
unchanged. Since \(.621s_4+.13(1.077)C<.2753\), we have
\[
 s(r)X_r\le(1-\lambda)s_0X_a+
                  \lambda(.2753B^2-.00029E).
\]
In the relative case of (1), the upper after dropping the energy and
dividing by \(B^2>0\) increases with \(r\) and is below \(-.00007\)
at \(b\).

In the absolute case return to the ordinary partition. Let \(F,T_0\)
denote its stability and the tripod stability, each centered at \(1/3\).
Take \(v_0=.9476,\ w=2v_0^2-1,\ u_0=.42\) and
\((h_0,k,\ell)=(6.2489,.45650,5.86885)\). For \(n\ge1\),
\[
 (n/b+h_0)b^n < k u_0^n+\ell(2v_0^n-w^n).
\]
Check through 49 by rationals. From 50 on,
\((n/b+h_0)(b/v_0)^n\) decreases from below \(\ell\), and
\(0<w<v_0\). Summing against the nonnegative Hermite weights, using
[rotation](THREE_CELL_ROTATION_SLOPE.md), WC2 at \(u_0\) and
\(F(b)\ge F(a)\), gives
\[
 F'(b)-T_0'(a)\le kT_0(u_0)+2\ell/3-h_0 T_0(a)-T_0'(a)-h_0G(a)
 <.0675-h_0G(a)
\]
by the [tripod formula](THREE_CELL_SCALED_HERMITE_CHORD.md).
By convexity of both functions, \(G(a)\le X_a\) and
\(1-h_0(b-a)>0\), for \(a\le r\le b\)
\[
 G(r)\le(1-h_0(r-a))G(a)+.0675(r-a)<-1.3\cdot10^{-6}.
\]

IB92 and equal-width rigidity handle \(B=0\). The outer exclusions
of MS1 hold on the entire band. Apply the
[dimension reduction, equality and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
and the previous interval to conclude AVM2.
By [CR6](THREE_CELL_CROSS_ROTATION.md) and IS92 some finite
cross-rotation level succeeds on \([a,b]\) with first-weight cutoff
\(9/(8\pi)-1.68\cdot10^{-7}\). Its size remains unspecified.

## Replay

Run with NumPy, python-flint and assertions enabled.

    python3 research/plurality-stability/check_three_cell_angular_variance_mixtures.py

The [checker](check_three_cell_angular_variance_mixtures.py) reuses the
MS1 input hashes and earlier continuum caps. Its default run checks
all seven new caps, distances, cover, terminal pivots, tail and scalar
comparisons. The option `--reuse-caps` skips the seven integrations.
The inherited estimates and analytic implications remain necessary.
