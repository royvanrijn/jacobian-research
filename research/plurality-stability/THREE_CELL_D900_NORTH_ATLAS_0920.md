# Complete D900 comparison on the north first-head rectangle

Let \(p(t)\in\Delta_3\) be any balanced measurable width law,
where \(t=|X|^2/2\) and \(d\nu(t)=e^{-t}dt\). For the two fixed physical
probes \(\phi_a\) write \(\int\phi_a(p-p_*)\,d\nu=(x_a,y_a-x_a,-y_a)\).
Both probes use the same labels.

If the first head \((x_1,y_1)\) lies in
\[
 [ .160,.231]\times[.196,.21035],
\]
then the aligned gain is strictly negative for every second head
throughout \([.892,.920]\). At \(.920\) the directed upper bound on the
aligned gain is \(-.00491962\). It applies to every ordinary angular
realization. Consequently the part of the exact joint polar body with
these first moments has compressed gain at most \(-.00491862\), with
the \(10^{-6}\) value error from (JP3) charged.
[Physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
· [Exact realization and value error](THREE_CELL_JOINT_POLAR_INTERPOLATION.md)

## A conditional outer polygon

Let \(F\) be the four vertices of the first rectangle. For a direction
\(v=(v_x,v_y)\), first-head price \(\eta=(\eta_x,\eta_y)\) and mass
price \(\xi\), put
\[
 \psi_1=-\eta_x\phi_1+v_x\phi_2,\qquad
 \psi_2=0,\qquad
 \psi_3=\eta_y\phi_1-v_y\phi_2.
\]
Gaussian balance and the pointwise width simplex imply
\[
 v\cdot(x_2,y_2)
 \le \max_{z\in F}\eta\cdot z+\frac{\sum_i\xi_i}{3}
          +\int_0^\infty \max_i\{\psi_i(t)-\xi_i\}\,d\nu(t).
 \tag{NA1}
\]
The two physical probe polynomials have ordinary mean zero.
The integral through \(t=40\) is bounded by the directed polynomial
support routine. The remaining tail costs at most
\(e^{-20}\sum_i\|\psi_i\|_2+e^{-40}\max_i|\xi_i|\).
Cauchy–Schwarz against \(1_{t\ge40}\) proves this bound, with each
Laguerre coefficient sum an upper bound on its polynomial's norm.
The same audit checks \(\|\phi_2\|_2^2<3\), so the second head lies in
\([-1,1]^2\) by balance and Cauchy–Schwarz. Clipping this square by
the sixteen certified instances of (NA1) gives the outer polygon.

## Complete pressure cover and correlation join

The eleven prices use the adaptive radial row and the first eighteen
angular Dirichlet forms in the completed ray comparison. Each price
has a directed continuum intercept. Exact transport puts the prices
on the common positive two-probe penalty of (PA7). A simultaneous
label permutation of both physical vectors leaves that quadratic
part invariant and permutes the affine price coefficients.
[Adaptive penalty](THREE_CELL_D900_ADAPTIVE_PILOT_PRICE_0920.md)
· [Continuum prices and transport](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md)

Split the first rectangle into four equal intervals in \(x_1\) and
two in \(y_1\). Intersect the certified second polygon with the
closed square mesh of spacing \(.024\), clipping the first and last
intervals on each axis at its extent. Every product of a first cell
and a nonempty clipped second cell uses one price with one fixed
label permutation. Because the price is convex in all four head
coordinates, its maximum over the product occurs at a vertex of
the product. The checker verifies the pressure at all vertices of
all 960 nonempty products. The partition into products covers the
whole feasible second head without restrictions on the profile or
its angles.

At \(.892\) there is pointwise strict loss on this first rectangle
from the direct exterior comparison, because
\(\lvert\beta_1\rvert\ge x_1\ge .160>.0259\).
The exact simplex-tangent deduction (SHC) joins to \(.920\) using
the uniform right reserve, since the right reserve required there
is less than \(.001568\). The join uses a fixed profile at the two
rates and includes both endpoints.
[Left exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md)
· [Exact simplex tangent](THREE_CELL_SCALED_HERMITE_CHORD.md#exact-simplex-tangent-when-only-left-strictness-is-available)

[Directed checker](check_three_cell_d900_north_atlas_0920.py)
· [Exact price and cell witnesses](three_cell_d900_north_atlas_0920.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_north_atlas_0920.py --jobs 4
~~~

## The adjoining northeast rectangle

The same conditional support and fixed-profile rate join apply when
the first head lies in \([.231,.3076]\times[.196,.21035]\). Here
the second polygon uses sixteen new support prices, and the 784
nonempty cell products use eleven continuum prices. The complete
directed upper on the aligned gain at \(.920\) is \(-.00195409\).
After paying \(10^{-6}\), the compressed polar gain is at most
\(-.00195309\) on this same realized domain. The \(.001568\) chord
debit is paid by the aligned upper, so the entire rectangle is
strictly suboptimal throughout \([.892,.920]\), for all angular
arrangements. Together the two rectangles cover
\([.160,.3076]\times[.196,.21035]\) in the first head, with every
second head allowed.

[Exact northeast witnesses](three_cell_d900_northeast_0920.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_north_atlas_0920.py --northeast --jobs 3
~~~


## The full upper strip

The west rectangle is \([.098,.160]\times[.196,.21035]\). Its first
coordinate uses eight pieces and the second-polygon mesh has spacing
\(.016\). Sixteen directed support prices give the second polygon.
Ten continuum prices cover the 4,208 nonempty products and give
an aligned loss above \(.00167090\) at \(.920\). The compressed polar
loss exceeds \(.00166990\) after its value error. The same
\(.001568\) joining debit gives strict loss throughout \([.892,.920]\).

Order the first-head label moments so that \(x_1\) is the largest
and \(-y_1\) is the smallest. Then \(x_1\ge y_1/2\) by the zero sum,
and \(x_1\le.3076\) by the [directed D900 cap](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md).
For \(y_1\in[.196,.21035]\) the three rectangles therefore cover every
feasible first head and every associated second head. The
[binary cap](THREE_CELL_D900_BINARY_CAP.md) covers \(y_1\ge.21035\).
Consequently every surviving head in this ordering has \(y_1<.196\).

[Exact western witnesses](three_cell_d900_northwest_0920.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_north_atlas_0920.py --northwest --jobs 3
~~~


## One affine support through the unclassified range

A single support price in (NA1) gives a joint bound on the same
two labelled coefficients for every balanced width law:
\[
 y_2 \ge .01443+\frac{232543865}{50331648}(y_1-.18525).
 \tag{NA2}
\]
Take \(v=(0,-3)\), \(\eta=(0,-232543865/16777216)\) and
\(\xi=(-110161313,-110161313,0)/16777216\). The directed upper
for \(-3y_2\) at \(y_1=.18525\) is below \(-.04329821\).
The \(y_1\) dependence in (NA1) is exactly affine before projection
on any first rectangle. In particular the eastern trial box
\[
 [ .230,.235375]\times[.18525,.196]\times
 [-.096,-.080]\times[-.08808171,-.080]
\]
has no balanced width law. The first-pair support polygon over an
entire larger region and its separately clipped second polygon
can include that box. Retaining the joint affine dependence
removes this artifact without a stability comparison or a
winning-score hypothesis.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_d900_north_atlas_0920.py --support-only
~~~
