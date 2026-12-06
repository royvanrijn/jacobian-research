# Five western common D900 moment ellipsoids through .920

For the common physical D900 probes, write their centered label
moments as \(\beta_a=(x_a,y_a-x_a,-y_a)\) for \(a=1,2\). Use
the same labels at both probes. Every balanced measurable planar width
law whose joint head belongs to one of the ellipsoids below has
strictly negative independently aligned-arc gain throughout
\([.892,.920]\). The same holds after any simultaneous label
permutation. Circular rearrangement gives strict suboptimality for
every ordinary angular arrangement of any covered widths.
[Physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).

An ellipsoid has the form
\[
  \sum_{j,k=1}^2\Theta_{jk}
       \langle\beta_j-b_j,\beta_k-b_k\rangle\le z.
\]
Use \(\Theta=3I_2\) in the first row and
\(\Theta=\left(\begin{smallmatrix}.896&-.343\-.343&2.854
\end{smallmatrix}\right)\) in the other four. The table shows rounded
centres in \((x_1,y_1,x_2,y_2)\) coordinates and rounded energy
radii. The receipt and formulas below define the exact ellipsoids.

| Price | \(x_1\) | \(y_1\) | \(x_2\) | \(y_2\) | \(z\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Neighbourhood | .152382 | .091805 | -.054868 | -.041458 | .01273811 |
| Follow 0 | .148184 | .063209 | .072298 | .094447 | .00363913 |
| Follow 1 | .156910 | .104862 | .061152 | -.022503 | .00499835 |
| Follow 2 | .168731 | .116420 | .050153 | -.009654 | .00469414 |
| Upper orbit | .149415 | .075644 | .074135 | .094492 | .00271938 |

In particular the first ellipsoid contains the complete product
\[
  [.135,.145]\times[.075,.091]\times[-.050,-.032]\times[-.040,-.020].
\]
The right endpoint reserve on that product exceeds \(.00959\)
after the polar value allowance. The first ellipsoid has Euclidean
squared radius \(52521361512411499769/12369505812480000000000\)
in the common pair of centered label planes.

## Exact whole-band comparison

For each packet the directed continuum replay at \(r=.920\) gives
an intercept strictly below its stored rational \(I\). It uses the
same radial and angular completions as (APC2). The truncated right
gain is therefore strictly below
\[
   I+\sum_{a=1}^{2}\eta_a\cdot\beta_a
        +\sum_{j,k=1}^2\Theta_{jk}\langle\beta_j,\beta_k\rangle.
\]
Here \(\eta_{a,i}\) is the stored integer price divided by \(2^{24}\).
The replay checks strict positivity of the operator completion for
each \(\Theta\).
[Common positive completion](THREE_CELL_D900_ADAPTIVE_PRICE_COVER_0920.md).

Let \(\eta^\circ_a\) denote the centered row obtained by subtracting
its label mean. Define the two rows \(b\) and the energy radius \(z\)
by
\[
   b=-\tfrac12\Theta^{-1}\eta^\circ,\qquad
   z=\sum_{j,k=1}^{2}\Theta_{jk}\langle b_j,b_k\rangle
          -I-10^{-6}-.001568 .
\]
Completing the square and paying the \(10^{-6}\) polar value
allowance give a right deficit greater than \(.001568\) throughout
the closed ellipsoid.
[Polar value allowance](THREE_CELL_JOINT_POLAR_INTERPOLATION.md).

Every ellipsoid enters the strict .892 exterior theorem. In
fact the variation of the first component of \(\beta_1\) is at
most \(\sqrt{(\Theta^{-1})_{11}z}\) by Cauchy–Schwarz. The checker
verifies the exact inequalities
\[
  b_{1,1}>.0259,\qquad
  (\Theta^{-1})_{11}z<(b_{1,1}-.0259)^2 .
\]
Hence \(|\beta_1|>.0259\) for each width law in the ellipsoid.
The permutation-invariant norm gives the same conclusion for all
simultaneous permutations.
[Strict .892 exterior comparison](THREE_CELL_D900_EXTERIOR_0892.md).

For one fixed width law the transformed squared-rate comparison
(SHC) requires a .920 reserve greater than the simplex tangent
debit. This debit is below \(.001568\) throughout the band by
directed arithmetic. The .892 strict loss and the .920 reserve
therefore give strict loss throughout the band.
[Squared-rate tangent comparison](THREE_CELL_SCALED_HERMITE_CHORD.md#exact-simplex-tangent-when-only-left-strictness-is-available).

The original worst western head product was previously left open
by a positive upper bound. Floating-point profile ascent over
that product found best observed aligned-arc gain \(-.0233479\)
on 121 panels. The directed certificate proves negativity on the
larger product above for arbitrary width laws and every compatible
angular arrangement.

[Exact packets](three_cell_d900_western_moment_ball_0920.json.xz)
· [Directed checker](check_three_cell_d900_western_moment_ball_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_western_moment_ball_0920.py --jobs 3
~~~
