# Simultaneous endpoint comparison through 361/400

Let \(T\) be the regular tripod. For a balanced Gaussian three-partition
\(P\), write \(G(r)=S_r(P)-S_r(T)\). Put
\[
 a=.9005,\qquad c=.9025=361/400,\qquad r=(1-t)a+tc.
\]
Use the [physical D900 first moment](THREE_CELL_D900_GLOBAL_PRICES.md)
of a planar partition, in decreasing label order
\(\beta=(x,y-x,-y)\), with \(B^2=2(x^2+y^2-xy)\).
It is the same moment at both endpoints.

**WC1.** If \(.01675\le B\le .097\), then for every \(0\le t\le1\)
\[
 (1-t)G(a)+tG(c)+11\cdot10^{-6}t(1-t)\le-7\cdot10^{-6}. \tag{1}
\]
In particular \(G(r)\le-7\cdot10^{-6}\) on this entire slab.
The reserve is specific to the indicated planar moment range.

**WC2.** In every dimension \(d\ge2\) and for \(0<r\le361/400\)
the regular tripod uniquely maximizes Gaussian noise stability over
balanced measurable three-partitions, up to orthogonal transformations,
label permutations and null sets. The balanced low-influence voting
consequence holds at each fixed rate in that interval.

## Joint optimization on one moment square

The [radial residual inequality](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md#retaining-the-radial-gram-residual)
works with the physical D900 probe by checking its own Gram matrix.
For each rate we use the [angular and radial price bound](THREE_CELL_RADIAL_ANGULAR_PRICES.md).
A record gives a bound on the independently aligned arc gain and hence
on \(G\). For its intercept ceiling \(w\), penalty \(\tau>0\) and
ordered prices \(\eta_1\le\eta_2\le\eta_3\) the bound is
\[
 U(x,y)=w+(\eta_1-\eta_2)x+(\eta_2-\eta_3)y+\tau B^2 .
\]
Indeed a simultaneous permutation of a record's tests is allowed by
label symmetry. Pairing the smallest price with the largest coordinate
minimizes the dot product. Ties cause no problem.

The search refitted the mean-zero radial step functions, angular
tests, balance multipliers and moment prices together at selected
moments. In the radial residual \(H\), changing the test \(g\) changes
both the linear term \(-2\langle Hg,z\rangle\) in the width response
and the intercept \(\langle g,Hg\rangle\). Holding this test fixed
while changing only the multipliers misses that freedom. The search
projected each step column to exact mean zero on the finite panels
and left the last panel zero. The floating search supplies candidates
only. For the proof the checker recomputes the radial Gram test,
the residual completion including exact balance, and the directed
angular and width support integral for every retained price.
There are 17 prices at \(a\), including six reused records, and
19 at \(c\). Each is valid for every profile at its rate.

For corner \(v\) and a pair of prices \(U,V\), write
\[
 D=11\cdot10^{-6},\qquad
 H_v(t)=(1-t)U(v)+tV(v)+Dt(1-t).
\]
Choose a single pair on a square \(Q\) by minimizing
\(\max_{v\in{\rm corners}(Q)}\max_{0\le t\le1}H_v(t)\).
The corner is common to the two terms. For every fixed \(t\)
the expression is convex in \((x,y)\), so a successful pair covers
the whole square for all \(t\), even if some corners are outside
the ordered sector. The sorted polynomial only has to bound the
gain on the ordered part.

For example, on \([20,22]\times[26,28]\) divided by 2048, taking
the best whole-square maximum at each endpoint and then maximizing
the chord gives a value greater than \(-6.694\cdot10^{-6}\).
The common-corner calculation with records 11 and 10 (zero-based,
reused records first) gives less than \(-7.471\cdot10^{-6}\).
Both comparisons use exact rational arithmetic on the full square.

### Verification of the cover

Use the root \([0,1/8]^2\), which contains the ordered sector of
the annulus since \(0\le x,y\le B\). For center \((x,y)\) and
half-side \(s\), discard a square only if it misses the order
\(x/2\le y\le2x\) or the closed norm range. The change in \(B^2\)
is bounded by \(s(|4x-2y|+|4y-2x|+6s)\) by direct expansion.
Bisect both coordinates if no pair certifies the square.

Only the choice of a candidate pair uses floating point. Round
each coefficient of \(1,x,y,B^2\) upwards to a multiple of
\(10^{-15}\), valid since these four quantities are nonnegative.
Clear denominators using the coordinate scale \(2^{25}\).
At each vertex add the target reserve to both endpoint bounds,
calling the resulting scaled integers \(p,q\). Let \(d\) be the
scaled debit and \(h=q-p+d\). Test
\[
 p,q\le0,\qquad 0<h<2d\ \Longrightarrow\ 4dp+h^2\le0 .
\]
These are the endpoint and interior vertex tests for \(p+ht-dt^2\).
A failed test at the smallest scale aborts the proof. The internal
run had 497 priced leaves using 54 distinct pairs and 296 discarded
leaves. This proves (1).

Positive Hermite weights make \(S_r(P)\) convex. The tripod has
\(S_r''(T)<5.5\) throughout by the directed bound in
[CT1](THREE_CELL_D900_CONTACT_9025.md#prices-at-the-two-endpoints).
The interpolation error for the gain is therefore at most
\(5.5(c-a)^2t(1-t)/2=Dt(1-t)\), proving WC1.
At \(t=11/20\) the correlation is .9016 and (1) gives
\(G(c)+(9/11)G(a)\le-17.677\cdot10^{-6}\), stronger than the
[CT2 target](THREE_CELL_D900_CONTACT_9025.md#retaining-the-gain-in-the-reverse-inequality).

## From planar profiles to all dimensions

Use the previously proved [CT1 inner and outer comparisons](THREE_CELL_D900_CONTACT_9025.md#prices-at-the-two-endpoints).
They give strict comparison on the slab for planar nontripods
with \(B\le.01675\) or \(B\ge.097\), including the excluded strips
and the zero-moment case. WC1 fills the entire intervening annulus.
This proof uses no assumption on a second moment in the annulus and
no rotation hierarchy. The lower interval through \(a\) is
[GP1–GP4](THREE_CELL_D900_GLOBAL_PRICES.md).
By [existence and dimension reduction](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences)
a maximizing partition in any dimension reduces to at most two
coordinates. A one-coordinate partition can also be viewed in the
plane. Thus the planar result gives uniqueness in every admissible
dimension. The same reference gives the fixed-rate Isaksson–Mossel
transfer. This proves WC2.

Two consequences follow without further optimization.

* By [CR6](THREE_CELL_CROSS_ROTATION.md#a-finite-criterion-for-equality-as-well-as-value),
  on the compact slab a finite level with first-weight cutoff
  \(p_1\le9/(8\pi)-.0000473\) must succeed. WC2 makes the required
  separation condition vacuous. This gives no level number or
  unrestricted rank bound without the cutoff.
* The [real-power compactness and local comparison](REAL_POWER_TRIPOD_PHASES.md)
  now give unique optimality for \(|q-2|<\delta\) and
  \(0<r\le.9025+\epsilon\) for some \(\delta,\epsilon>0\).
  The extension is qualitative.

## Reproduction

Run the [checker](check_three_cell_d900_weighted.py) with
[the new rational inputs](three_cell_d900_weighted.json.xz)
and [the reused single prices](three_cell_d900_global_prices.json.xz).
The full run recomputes all 36 intercept bounds. The option
--cover-only assumes these ceilings. The earlier inner, outer,
curvature and lower-interval proofs retain their own replays.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_d900_weighted.py --workers 8
```
