# Recentered signed prices and their finite relaxed objective

Use the full sharp .920 row, two physical Laguerre probes, and
the directed \(c=.8,\Theta\) compression of the complete far-corner
comparison. The first-moment rectangles are
\[
  [.208,.229]\times[.106,.125],\qquad
  [.172,.201]\times[.166,.196].
\]
The two tested moment heads are close to the attained worst prices
for the respective broad regional witnesses. To obtain feasible
heads on the 77-panel working grid, use the original first moment,
maximize a fixed second-moment price by LP, and mix 1.5 percent of a
strictly interior feasible assignment into the optimizing profile.
The sampled fixed-moment absolute price is then optimized over the
radial and angular templates and all six independent equality
multipliers. The numerically attained ordinary aligned gain and
the upper price at each fixed head are separate quantities.

For a continuum region the verifier combines the fixed head price
with the 16 directed conditional support inequalities for each
entire first box. Clip the resulting second-moment polygon with a
single affine halfspace and maximize the paired quadratic price
over the vertices. This is a joint Gaussian support computation.
It permits arbitrary measurable widths on the certified set and
has no spatial regularity hypothesis.

## Continuous regional comparison

The independently aligned-arc gain relative to the simplex is strictly
negative throughout \([.892,.920]\) in the two specified balanced
width regions, using the same label order for both radial probes.

| First-moment rectangle | Second-moment constraint | Directed upper at .920 |
| --- | --- | ---: |
| \([.208,.229]\times[.106,.125]\) | \(y_2-(5/9)x_2\le -.230\) | \(-.03542574523\) |
| \([.172,.201]\times[.166,.196]\) | \(x_2-.65y_2\ge .196\) | \(-.01723711902\) |

Decimal uppers in the table are shown rounded. The respective strict
right reserves are .035 and .017. The [canonical .892 exterior
comparison](THREE_CELL_D900_EXTERIOR_0892.md) supplies a strict
left debit \(A(p)>0\) for each fixed profile because
\(\lvert\beta_1\rvert\ge x_1>.0259\).
The aligned-arc value for fixed widths is convex in the rate, and the
simplex curvature is at most 7.5 by the established [same-profile
join](THREE_CELL_D900_JOINT_MOMENT_0920.md#the-same-profile-interval-join).
The interpolated deficit is at least
\[
 A(p)(1-v)+Bv-.00294v(1-v)
\]
for interpolation fraction \(v\), where \(B\) is the corresponding
strict right reserve. This is positive because \(B>.00294\).
The comparison requires no lower bound for \(A(p)\) uniform over a
whole projected moment region.

## What convexification could prevent

Work with finitely many radial panels and retained angular blocks.
Let \(K_0\) be the radial kernel and \(H=cD-K_0+P^{\mathsf T}\Theta P\)
its positive balanced residual. Let \(A_m\) be the positive angular
Laplacians restricted to the test directions used in the price.
At panel \(s\) let \(\mu_s\) range over probability measures on the
width triangle and denote
\[
 \bar z_s=\int(p-{\bf1}/3)\,d\mu_s,\qquad
 \bar h_{m,s}=\int\sin(m\pi p)\,d\mu_s.
\]
Constrain \(\bar z\) to have exact signed probe moments and ordinary
Gaussian balance. Write \(d_{m,s}\) for the radial row of angular
mode \(m\). The maximal relaxed value is the maximum of
\[
 \sum_{a,b}\Theta_{ab}\,\beta_a\cdot\beta_b
 +\sum_s\int\left[cD_s|p-{\bf1}/3|^2
       +\sum_m d_{m,s}\bigl(|\sin(m\pi p)|^2
                  -3\sin^2(m\pi/3)\bigr)\right]\,d\mu_s
 -\langle\bar z,H\bar z\rangle
 -\sum_m\langle\bar h_m,A_m\bar h_m\rangle .
\]
The cost keeps the whole sampled diagonal row. In the last term
a block can be zero when its angular test is omitted.
The signed prices are its dual. Append the free equality
multipliers and use the exact identity
\[
 -\langle x,Bx\rangle =
 \inf_y\{\langle y,By\rangle-2\langle y,Bx\rangle\},\qquad B\succeq0.
\]
For \(H\) first project the radial mean to the balanced space in
this identity. Once the balance constraints hold the projection
is the identity. Before imposing them it gives an affine dependence
on each panel mean. Sion's minimax corollary on p. 174 applies
because the product of panel probability measures is compact convex
in the weak topology and the quadratic forms in the dual variables
are convex. Supremum over one probability measure then becomes
pointwise support over the width triangle. On a finite width grid
the same argument uses a finite simplex of probabilities. [Sion, one-compact-space corollary on p. 174](https://doi.org/10.2140/pjm.1958.8.171)

This characterization identifies which relaxation creates a gap.
At any feasible mixed assignment its relaxed gain equals the finite
mixed Fourier gain plus radial local variance
\(c\sum_sD_s(\int|z|^2-\lvert\bar z_s\rvert^2)\),
angular local variances
\(\sum_{m,s}d_{m,s}(\int|h_m|^2-\lvert\bar h_{m,s}\rvert^2)\),
and the unused angular Laplacian energy. The optimized radial
tangent leaves no extra \(H\)-norm error in this formula. A feasible
positive relaxed value would establish an obstruction for that
finite price family. A feasible negative value gives a lower
bound on the relaxed maximum. A negative upper price
certifies the corresponding finite relaxation.

The fixed extreme-ray numerical test gives feasible relaxed primal
value \(-.16614936\) and sampled dual upper \(-.15462919\).
The corresponding figures for the second extreme are \(-.17994846\)
and \(-.17221027\). Radial and angular local variances in those two
primal witnesses contribute \(.0228573,.0203732\) and
\(.0395652,.0290238\) respectively. Unused angular energies are below
.000095. These data describe the finite mixed profile relaxation at
the selected fixed heads. The directed regions above use the full
sharp row and signed comparison for measurable profiles.

## Angular row choice for a mixed profile

For any symmetric nonnegative angular radial kernel \(K_m\), a
positive bounded weight \(a\) with bounded reciprocal gives an
alternative diagonal \(d_a=(K_ma)/a\). The symmetric square identity is
\[
 \langle d_a f,f\rangle-\langle f,K_m f\rangle
 =\frac12\iint K_m(t,s)a(t)a(s)
       \left(\frac{f(t)}{a(t)}-\frac{f(s)}{a(s)}\right)^2d\nu(t)d\nu(s).
\]
Use that operator in the signed square completion. At a mixed
profile with angular mean \(\bar h\) and conditional variance \(v\),
optimizing the residual test gives the cost
\(\langle\bar h,K_m\bar h\rangle+\int d_a v\,d\nu\).
Optimizing the positive weight further replaces the last integral
by \(\langle\sqrt v,K_m\sqrt v\rangle\). The lower bound follows
from the square identity with \(f=\sqrt v\). To attain the infimum
use \(a=\sqrt{v+\delta}\) and let \(\delta\downarrow0\).
The integrand \(v(t)\sqrt{v(s)+\delta}/\sqrt{v(t)+\delta}\) is
bounded by \(\sqrt{v(t)}\sqrt{v(s)+\delta}\), so dominated convergence
applies for the bounded width-derived variances and integrable kernels.
A deterministic profile has zero conditional variance.

On the two broad boxes, a sampled pilot optimizing separate positive
weights for the first three angular kernels moved the full-box upper
prices from \(.02780,.01647\) to \(.02726,.01559\), respectively.
The change left the sampled price positive in both boxes. A separate
[directed obstruction](THREE_CELL_D900_SINGLE_PRICE_OBSTRUCTION_0920.md)
isolates a loss from the common head quadratic even when every atom
in its matching law corresponds to a feasible profile.

## Replay

From the canonical WSL checkout, with both BLAS thread counts set to one:

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_recenter_0920.py

The checker reads the two adjacent rational price and support inputs.
The finite pressure experiments describe how the multipliers were chosen.
Their optimization and sampled integrals play no role in the directed result.

## Clipped left reserves for the full first rectangles

Intersect the complete ordered .892 exterior triangles with
each of the two first rectangles. Neither rectangle intersects
any .892 inner leaf. The ray rectangle meets 23 exterior leaves
and the central rectangle meets 11. Recompute just the raw price
packets needed by those leaves and apply the original directed
mixture formulas. The resulting price for each clipped polygon
is convex. Its maximum is consequently bounded by evaluating
the vertices of that polygon. The strict lower reserves at .892
are respectively \(.000126126\) and \(.0006994055\), with no
further condition on the higher moments.

The [piecewise squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md#piecewise-curvature-on-892920)
then needs only a right deficit of \(.000900\) for the ray
rectangle. With that deficit, the normalized deficit would stay
above \(9.24\cdot10^{-6}\) throughout the band. The two
endpoints must bound the same width profile.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_clipped_left_0892.py ray
    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_clipped_left_0892.py low

The [complete negative-ray comparison](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md)
uses this join on the full physical half-space \(x_2\le0\) in
the ray first rectangle.

The same clipping calculation improves the join on two subregions
of the ray first rectangle. These conditions concern the .920
physical first head and are independent of every higher head coordinate.

| First-head restriction | Verified left reserve at .892 | Sufficient right reserve at .920 |
| --- | ---: | ---: |
| \(y_1\le.114\) | .0010090 | .000200 |
| \(x_1\le.209,\ y_1\ge.124\) | .0003919 | .000500 |

For each row, maximize the original .892 prices over the additional
clipped polygons and use the same verified piecewise curvature
chord. The right reserve in the last column is an endpoint hypothesis.

The [complete upper positive-ray comparison](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md)
uses the whole-ray left reserve on \(x_2\ge0,\ y_2\ge.14\).

Within this ray first rectangle, the remaining physical condition is
\[
  x_2>0,\qquad y_2<.14,\qquad y_2-(5/9)x_2>-.230 .
\]
This follows by taking the union of the negative-ray and upper
positive-ray comparisons with the first region of the recentered
price table above.

The [positive-ray corner comparison](THREE_CELL_D900_POSITIVE_CORNER_0920.md)
closes two phase boxes and one phase ellipsoid in the low positive-ray slice,
using the stronger clipped left reserve on the upper-left first-head corner.

## A single .892 price strengthens the whole ray join

The original \(.892\) atlas used price recipe 121 on some leaves.
That recipe comes from raw price 47 and applies on the entire
first-head ray rectangle. The original price inequality bounds the
aligned-arc gain at every head in the rectangle.
The outside quadratic has a nonnegative coefficient, so its
maximum on either rectangle is at a vertex. The same directed
intercept serves all the vertices in both rows.

| First physical head at .920 | Directed \(.892\) gain upper | Sufficient \(.920\) deficit | Normalized chord surplus |
| --- | ---: | ---: | ---: |
| \([.208,.229]\times[.106,.125]\) | \(-.00060704205\) | \(.000300\) | \(>1.0777\cdot10^{-5}\) |
| \([.227,.229]\times[.124,.125]\) | \(-.00103135921\) | \(.000100\) | \(>3.0024\cdot10^{-6}\) |

The chord uses the rounded left reserves \(.000607\) and
\(.001030\), respectively. The previous conditions remain sufficient.
The new right reserves are still obligations on the unresolved region.
The existing clipped-left replay checks both rows.

The [two upper-right reference ellipsoids](THREE_CELL_D900_POSITIVE_UPPER_RIGHT_0920.md)
use the single-price joins above. A [retained radial
residual](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md) enlarges
each ellipsoid on the stated affine half-space of full width profiles.

The [interpolated price corridors](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md)
join the upper-left and upper-right reference heads. They use the full
common residual Gram of the two templates. The
[directed observer support](THREE_CELL_D900_SHARED_PRICE_RESIDUAL.md)
also enlarges the upper-right ellipsoid cuts on a half-space of the
original head coordinates.

The [southern directional comparisons](THREE_CELL_D900_SOUTHERN_DIRECTIONAL_0920.md)
add two half-ellipsoids and two moving corridors from the low-\(y_1\) strip.
The [signed finite-row angular split](THREE_CELL_SIGNED_ANGULAR_GAMMA_SPLIT.md)
certifies the two positive angular directions and the negative complement
at both .920 and .950.

Within the remaining low positive ray, [two whole observer
superlevels](THREE_CELL_D900_OBSERVER_GATE_INCLUSION_0920.md)
are excluded by the head gate alone. Conditional support
bounds imply entry into the price ellipsoid with the required
residual reserve.

The [second-observer superlevels](THREE_CELL_D900_SOUTHERN_OBSERVER_0920.md)
add a complementary comparison in the region below the first observer
gate. They use conditional affine support on the common width profile.
The [joint spectral support](THREE_CELL_SIGNED_ANGULAR_JOINT_SUPPORT_0920.md)
also carries the signed angular observations in the same profile.

The [southern axial tube](THREE_CELL_D900_SOUTHERN_CAP_TUBE_0920.md)
covers the supported axial span from .069 in the southern first
rectangle at the stated transverse radii. The
[far cap proof](THREE_CELL_D900_FAR_SOUTHERN_CAP_0920.md) removes the
transverse radius condition from axial height .096 throughout the
full first rectangle.

The far-cap comparison uses the same directed quadrature in both
rounds. The first affine upper is \(+.00381624\). Pricing that
affine expression as a joint constraint leaves a second upper below
\(-.00154512\). The first upper was slack in the priced comparison.
The remaining low-positive region includes profiles below both
observer gates and outside the transverse tubes with axial height
below .096. The [.950 sampled prices](THREE_CELL_D900_BINARY_ANNULUS.md)
remain positive upper estimates at the iteration limit. Positive actual aligned gain at .950 remains unverified.


The [transported central trees](THREE_CELL_D900_CENTRAL_TRANSPORT_0920.md)
extend each of the two complete central regions by shifting a
physical head constraint. The same proof gives a full affine
annulus cap in the first physical head.


The [two shared-price central caps](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md)
contract the complete low cap and upper shoulder using support planes
from the older complete trees. The
[signed middle cap](THREE_CELL_D900_SIGNED_MIDDLE_0920.md) keeps the
full negative angular term and extends the far cap to axial height
.086 when the first physical head lies in the stated middle
rectangle.
