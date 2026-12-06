# A four-probe central width region through .950

Let \(p(t)\) be the width profile of a balanced planar three-cell Gaussian
partition. Set \(z=p-(1/3,1/3,1/3)\) and \(d\nu(t)=e^{-t}\,dt\). Use
the rank-four system in
[FH1–FH2](THREE_CELL_HIGH_ALIGNED_HERMITE.md#retaining-both-920-d900-probes-throughout-892950).
The first two \(b_j\) are the physical .920 D900 probes. The last two
and the positive definite matrix \(\Theta\) come from the same
[exact FH packet](three_cell_d900_retained_radial_heads_0950.json).
For \(\beta_j=\int b_jz\,d\nu=(x_j,y_j-x_j,-y_j)\), write
\(h=(x_1,y_1,\ldots,x_4,y_4)\) and set
\(Q=\Theta\otimes\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\).
The exact rational center \(h_0\) in the packet is approximately
\[
 (.17438688,.16633868,.12243788,.14156723,
  -.01982110,-.04010768,-.01067579,-.00486832).
\]

**FC1.** Suppose
\[
  (x_1,y_1,x_2,y_2)\in
  [.172,.201]\times[.166,.196]\times[.105,.280]\times[.080,.230]
\]
and \((h-h_0)^{\mathsf T}Q(h-h_0)\le R^2+.1078(y_1-.166)\).
Then throughout \([.892,.950]\), the partition's stability is below
the simplex stability by more than the following amounts.

| Radius \(R\) | Uniform deficit |
| --- | ---: |
| \(.043\) | \(.0000575\) |
| \(.040\) | \(.0003055\) |

The result allows arbitrary widths within the label simplex and arbitrary
angular assignments. It is a comparison on the stated joint head region.

## Signed support on one width profile

Take the lower FH row \(d_\ell\) at \(\ell=.892\) and its multiplication
operator \(D\). Put \(c=.768\), \(\tau=.001353\), and let \(K_{r,96}\)
denote the radial operator with Laguerre degrees 1 through 96 at \(r\).
For \(Bv=(\int b_jv\,d\nu)_{j=1}^4\), the operator
\[
 R_0=(c-\tau)D-K_{r,96}+B^*\Theta B
\]
is positive on the balanced radial space. The checker verifies the
inverse-Gram matrix for each of the four pricing rates, including
the \(\tau D\) radial tail bound. Thus the radial gain is at most
\[
 c\sum_i\langle z_i,Dz_i\rangle+h^{\mathsf T}Qh
 -\sum_i\langle z_i,R_0z_i\rangle.
\]
Use the exact tangent
\[
 -\langle z_i,R_0z_i\rangle
 \le \langle g_i,R_0g_i\rangle-2\langle z_i,R_0g_i\rangle
\]
with a different balanced rational radial template \(g\) at each pricing
rate. Apply the same signed calculation to the first 18 angular
Dirichlet residuals with their own step templates. The other angular
Dirichlet residuals are nonnegative and may be discarded. The pointwise
angular loss comes from the positive diagonal terms in
[DV7](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#every-angular-diagonal-degree-favors-equal-widths).
The verification keeps a positive polar head and also charges the
whole possible angular gain beyond its truncation order \(N\) by
\((1+r)r^{N+1}\). This follows by Parseval on each circle and Jensen for
the positive polar expansion. The Gaussian tail above \(t=16\) uses the
exact full diagonal lower row for the unpriced part and the usual
incomplete-Gamma and Laguerre price tails.

Use an additional linear head price \(e\cdot h\) and a balance price.
The resulting support uses one common width triple in each radial
slice. The verifier applies the existing
[directed secant and dependent-rounding calculation](check_three_cell_radial_angular_price_secants.py)
with the FH lower radial row and the full width triangle. Both the radial
and angular signed linear terms use the same widths. The intercept
bounds the gain after removing \(h^{\mathsf T}Qh+e\cdot h\);
it includes the verified costs of the radial and angular templates.
The rounding of the radial Laguerre price is charged with its full
coefficient error. The radial Taylor enclosures evaluate the exact
midpoint translation of the finite polynomial by Arb composition and
bound the remaining polynomial on the panel by its absolute coefficient
sum in the radius.

Write the four physical coordinate intervals as \(Ah\le b\).
For any nonnegative \(\lambda\), put \(d=e-A^{\mathsf T}\lambda\).
The amount added to the intercept on the entire head region is at most
\[
 \lambda\cdot b+h_0^{\mathsf T}Qh_0+d\cdot h_0+R^2+
 R\sqrt{(2Qh_0+d)^{\mathsf T}Q^{-1}(2Qh_0+d)}.
\]
This follows by expanding the quadratic at \(h_0\) and taking the dual
norm on the single \(Q\)-ball. To use the enlargement in FC1, set
\(s=y_1-.166\ge0\). The exact price has a single nonzero multiplier
\(\lambda_4\) on the lower \(y_1\) constraint. Keeping its slack subtracts
\(\lambda_4s\). If \(\alpha\) denotes the displayed dual norm, replacing
\(R\) by \(\sqrt{R^2+.1078s}\) costs at most
\(.1078s(1+\alpha/(2R))\). The checker verifies that this coefficient is
less than \(\lambda_4\) at both radii and all four rates. The comparison
uses the common head quadratic including its off-diagonal entries.
The exact bounds use fresh
signed templates and prices at the following four rates.

| Rate \(r\) | \(N\) | Deficit reserve at \(R=.043\) | Deficit reserve at \(R=.040\) |
| --- | ---: | ---: | ---: |
| .892 | 114 | .00515 | .00540 |
| .935 | 174 | .00168 | .00193 |
| .9425 | 190 | .000878 | .00112 |
| .950 | 208 | .000058 | .000308 |

Each test uses denominator 180 for the width grid and mesh
\(1/308\) in \(\sqrt t\), refined at every step boundary. All data and
the head region are fixed across the pricing rates. The
[squared-rate chord](check_three_cell_scaled_hermite_chord.py) therefore
applies to the deficit of each same actual partition. Its curvature
majorants on the three subintervals are \(2.43,2.95,3.60\).
The directed chord combined with the exact reserves gives the two
uniform bounds in FC1.

## Attainment and comparison with previous regions

The exact packet contains an ordinary balanced width law with squared
\(Q\)-distance below \(7\cdot10^{-10}\) from \(h_0\) and all four physical
coordinates strictly inside the listed intervals. It is realized, for
example, by partitioning each circle into three consecutive arcs with
those widths. The first D900 coordinate \(y_1<.167\) is outside the
[outer cap](THREE_CELL_D900_BINARY_CAP.md) and the
[far triangular and wider binary regions](THREE_CELL_D900_BINARY_ANNULUS.md).
The exact AP7 moments lie in \((-.107,.120)\), so the width law is
outside the
[AP7 positive, spread and tilted exclusions](THREE_CELL_RADIAL_MINIMUM_PRESSURE.md).
Each of its normalized first sine means exceeds .60, so it is also
outside the
[first-phase spectator exclusion](THREE_CELL_RADIAL_SPECTATOR_CONCENTRATION.md#a-first-phase-criterion-through-975).
A second exact ordinary width law has \(y_1\) in \((.18902,.18903)\)
and squared \(Q\)-distance in \((.00428,.00429)\). It is outside the
unexpanded ball of radius .043 and satisfies the expanded condition.

[Directed comparison and complete same-partition join](check_three_cell_d900_four_probe_central_0950.py)
· [Exact four-price packet](three_cell_d900_four_probe_central_0950.json.xz).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_four_probe_central_0950.py --workers 4
~~~
