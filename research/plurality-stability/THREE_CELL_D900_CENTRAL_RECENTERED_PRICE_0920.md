# A recentered ellipsoid in the .920 central head region

Let \(p(t)\) be an arbitrary balanced width profile. Write
\(\beta_a=(x_a,y_a-x_a,-y_a)\) for its two
[fixed physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
and use the two ordinary three-label sine means of the
[two-harmonic comparison](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md).
Let \(h\) be this ten-coordinate head, with the angular means divided
by their finite harmonic row masses. Use polar order 186.

The [exact input](three_cell_d900_central_recentered_price_0920.json.xz)
gives a rational center \(h_0\). Its physical part is approximately
\((.17870270,.16600000,.14822603,.12172353)\).
Let \(T\) and \(d_i>0\) be the verified diagonalizing map and
quadratic weights of the existing west head comparison.
Every balanced width profile satisfying
\[
  (x_1,y_1)\in[.172,.201]\times[.166,.196],
  \qquad
  \sum_{i=1}^{10}d_i\big((T(h-h_0))_i\big)^2 \le (.0108)^2
\]
is strictly suboptimal for the aligned-arc comparison throughout
\([.892,.920]\). The condition uses only the ten head coordinates.
All remaining angular and radial degrees are allowed.

## A fresh exact pointwise price

The price retains the positive radial form and first two angular
variance forms of the west proof. Its radial test is a new rational
balanced step displacement. The eighteen angular templates and all
linear mass and head prices are also fitted anew.
The directed intercept replay maximizes the score over the complete
width triangle on every radius. In particular it prices the local
squared width and sine fields before taking the envelope.
The score and tail enclosures are those of the existing signed
two-harmonic comparison. They do not use the reported optimum of
the finite fitting problem.

The new intercept is at most \(.107268490165\).
At the rational center the complete price is below \(-.00568924\).
Write this upper price in diagonal coordinates as
\(C+\ell\cdot z+\sum_i d_i z_i^2\), using the certified upper
coefficients of the angular squares. A displacement \(w=z-Th_0\)
in the claimed ellipsoid pays a quadratic increment at most \((.0108)^2\).
The first rectangle supplies the linear inequality
\[
 - (T^{-1}w)_2 \le (h_0)_2-.166 .
\]
Subtract its normal from the price gradient with the
nonnegative rational multiplier in the input. This reduces the
gradient's dual \(d\)-norm below \(.491993\).
A directed Cauchy–Schwarz bound on the residual gradient gives
a gain upper below \(-.000259\) on the entire intersection of the
ellipsoid and the first rectangle.

The [clipped .892 comparison](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
has deficit \(.0006994055\) throughout the first rectangle.
The \(.920\) deficit \(.00023\) gives the strict
[same-profile chord](THREE_CELL_SCALED_HERMITE_CHORD.md), with
surplus greater than \(4.84\cdot10^{-7}\). The head and the price
always refer to the same width profile.

## An attained head in the new ellipsoid

The second finite width law in the
[central price-hull record](THREE_CELL_D900_CENTRAL_SHARED_CAPS_0920.md#panel-averaged-residuals-and-the-interlacing-variance)
has squared distance from \(h_0\) below \(1.29\cdot10^{-8}\) in
the verified head quadratic. Its physical coordinates are
approximately \((.17869601,.16600013,.14814087,.12183282)\).
It lies inside the first rectangle and outside the previous
lower cap, upper shoulder, and vertical strip. Only its head
moments enter this membership check. Ordinary interlacing
preserves the balance and approximates those moments, so
sufficiently fine ordinary profiles enter the same strict
neighborhood. The multiplication-row variance in the
price-hull diagnostic does not enter the new comparison.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_central_recentered_price_0920.py

The [checker](check_three_cell_d900_central_recentered_price_0920.py)
replays the pointwise intercept, ellipsoid and membership checks.
The optional \(\texttt{--cached-price}\) uses the already enclosed
intercept and replays the remaining checks.

## Radius test with a jointly fitted whole-ball price

A whole-ball minimax fit proposed an excess upper of approximately
\(-.00150224\) at radius .035. The directed replay of that trial
instead bounds the excess by \(.00156239\), and the same replayed
price gives \(.00073589\) at radius .025. When holding the rounded
price fixed, refining the width mesh from 10 to 40 on the 77 radial
panels increases the sampled pointwise intercept by about .000715.
Splitting each radial panel into four at the finer width mesh
increases it by a further .002233. The remaining distance to the
directed intercept is .000103, and coefficient rounding and the
ellipsoid enclosure together account for about \(10^{-8}\) in the
whole-ball upper. This trial identifies radial resolution of the
pointwise support during fitting as the largest loss. It leaves the
larger ellipsoids open.
