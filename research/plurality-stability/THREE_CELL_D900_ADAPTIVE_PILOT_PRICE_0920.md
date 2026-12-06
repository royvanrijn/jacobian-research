# Direct comparison on the complete .920 pilot fibre

Let \(p(t)\) be the circular widths of an ordinary balanced planar
partition. Use the two fixed physical D900 probes
\(\phi_1,\phi_2\), with the labelled moments
\(\beta_a=\int\phi_a(p-\mathbf 1/3)\,d\nu=(x_a,y_a-x_a,-y_a)\).
Define the exact head box by its center and half-widths
\[
  (x_1,y_1,x_2,y_2)_*=(.21199234,.10773286,.10084553,.05239765),
  \qquad
  h=(.0039,.0017,.005,.005).
\]
Every profile on this entire box has strict aligned-arc comparison
throughout \([.892,.920]\). Its deficit at \(.920\) exceeds \(.00045\).
This bounds every angular realization and places no restrictions on
the width law beyond its usual Gaussian balance and the displayed
head conditions. In particular it excludes the whole exact
four-probe fibre of the numerical joint polar pilot.

There is also a larger comparison defined by a single quadratic sublevel.
Let \(\eta_a\) be the two dyadic label-price vectors in the
[exact receipt](three_cell_d900_adaptive_pilot_price_0920.json.xz),
each stored with denominator \(2^{24}\), and put
\[
 {\cal U}(\beta)=.82985343+\sum_{a=1}^2\eta_a\cdot\beta_a
                                  +10\sum_{a=1}^2|\beta_a|^2 .
 \tag{PA1}
\]
For every ordinary labelled width law the aligned-arc gain at
\(.920\) is at most \({\cal U}(\beta)\).
The sublevel \({\cal U}(\beta)\le-.000300\), intersected with
\([.208,.229]\times[.106,.125]\) in the first physical head,
has strict comparison throughout \([.892,.920]\).
The fixed-rate bound (PA1) itself does not require that rectangle.

For an explicit subset of this sublevel, put
\(\beta_a^\star=-(\eta_a-\overline\eta_a\mathbf1)/20\), where
\(\overline\eta_a\) is the mean of the three label prices.
Completing the square in (PA1) gives a strict deficit greater
than \(.00045\) on the whole ball
\[
           \sum_{a=1}^2|\beta_a-\beta_a^\star|^2\le(.016)^2
 \qquad (r=.920).
\]
Its center in the four physical coordinates is approximately
\((.21377610,.10867272,.09907133,.05154614)\).
The exact rational price defines its center.
The intersection of the ball with the first rectangle also joins
over the full correlation band. The pilot lies in this ball as
well as the displayed box.

The same row and pointwise support also cover the larger box
\[
  [.208,.222]\times[.106,.114]\times[.093,.108]\times[.045,.061].
\]
The aligned deficit at \(.920\) exceeds \(.00089848\) there, and
the first rectangle again gives the full correlation band.
The comparison follows from the reduced-penalty transfer below.

[Physical probe definitions](THREE_CELL_D900_JOINT_MOMENT_0920.md)
· [Labeled pilot input](three_cell_joint_polar_interpolation_pilot.json)
· [Joint polar moment body and exact realization](THREE_CELL_JOINT_POLAR_INTERPOLATION.md).

## A variable radial row on the exact moment family

The constant diagonal row loses pressure from independent
local variation of the widths. Let \(c(t)\) be the positive
piecewise constant schedule in the receipt. Every coefficient is
less than one. Its purpose is to lower the radial pressure where
the local width can mix and pay the remaining radial quadratic
on the same fibre by a weighted operator inequality.

Use the sharp lower row \(d_*\) at \(r_0=.920\), the radial
head \(Q_N=\sum_{j=1}^{64}r_0^{2j}L_j\otimes L_j\) on the
ordinarily centered Laguerre modes, and the radial tail cap
\(e=1559657/5000000000\) in units of \(d_*\).
On each balanced scalar label component define
\[
            H=M_{(c-e)d_*}-Q_N
                         +10\sum_{a=1}^2\phi_a\otimes\phi_a .
 \tag{PA2}
\]
Take the reciprocal Gram \(G\) in the actual weight
\((c-e)d_*\,d\nu\), using the ordinarily centered basis of the
finite radial head. The replay splits the sharp lower-row panels
at every schedule break. The ordinary balance correction is
common across the split panels. If \(B\) expresses the two physical
probe coefficients relative to the \(r_0^jL_j\) head variables,
the inverse-Gram test is
\[
                   G^{-1}-I+10BB^{\mathsf T}\succ0 .
 \tag{PA3}
\]
The replay gives a positive pivot greater than \(.66\).
The inequality \(\|a\|_{G^{-1}}^2\le\int (c-e)d_*|z|^2d\nu\)
for the finite head of a balanced field proves \(H\succeq0\).
The original sharp row still controls the entire omitted radial
tail with the displayed cap \(e\).

Write \(z=p-\mathbf 1/3\), and use the exact balanced step template
\(g\) in the receipt. The radial completion uses
\[
     -\langle z,H z\rangle
           \le -2\langle H g,z\rangle+\langle g,Hg\rangle .
\]
This retains the physical probe penalty \(10\sum_a|\beta_a|^2\)
outside the price and the two physical probes in the affine label
prices. Every radial component belongs to the same candidate width
law. The checker verifies the step template's ordinary balance
exactly. The radial penalty uses incomplete Gamma panel integrals
and the polynomial part of \(Hg\) uses the Laguerre primitives.

## Exact price transport with a smaller moment penalty

The same continuum Gram also passes with \(3BB^{\mathsf T}\)
in (PA3), with a positive pivot greater than \(.54\).
Write \(b_g=(\int\phi_a g\,d\nu)_{a=1,2}\).
Decrease the outer moment coefficient from \(10\) to \(3\) and
increase the affine price vector from \(\eta\) to \(\eta+14b_g\).
The response coefficient inside the support is unchanged, since
the change in \(2Hg\) cancels the affine change. The fixed
completion cost decreases by \(7\|b_g\|^2\). Hence (PA1)
transports to the stronger exact upper
\[
                  {\cal U}_3(\beta)={\cal U}(\beta)-7\|\beta-b_g\|^2.
 \tag{PA4}
\]
No further angular support integration or width hypothesis is
required for this transport.

In the two zero-sum label planes let \(\beta_3^\star\) be
\(-(\eta+14b_g)/6\) after orthogonal projection to those planes.
The full sublevel for right reserve \(.000300\) is
\[
  3\|\beta-\beta_3^\star\|^2
  \le -.000300-C_3,\qquad
  C_3=.82985343-7\|b_g\|^2-3\|\beta_3^\star\|^2 .
 \tag{PA5}
\]
Its radius exceeds \(.03131\). Every head in this sublevel is
strictly compared at \(.920\), and its intersection with the
first rectangle is compared on \([.892,.920]\).
The larger box above uses (PA4) at all sixteen vertices.
Taking the common exact labelled probes for the stored width law
whose key is \((.222,.111;.114,.063)\), their distance from
\(\beta^\star\) is greater than \(.02177\). The replay verifies
from the actual rational law that (PA4) gives endpoint deficit
greater than \(.00142\) at this head. The four numbers in the key
are only the lookup identifier for this attainment test.

## The sharp two-probe penalty for this row

Set \(D=G^{-1}-I\). Take a right inverse \(V\) of \(B^{\mathsf T}\)
supported on its first two coordinates. For the other 62 indices use
the basis vectors \(Z_j=e_j-VB^{\mathsf T}e_j\) of its kernel. Then
\([Z,V]\) is invertible. In these coordinates the matrix
\(D+B\Theta B^{\mathsf T}\) has the leading block \(C=Z^{\mathsf T}DZ\),
cross block \(E=Z^{\mathsf T}DV\), and trailing block
\(V^{\mathsf T}DV+\Theta\). The replay proves \(C\succ0\) with
elimination pivots greater than \(.7055\). Completing the square
in the first block gives the exact monotone test
\[
  D+B\Theta B^{\mathsf T}\succeq 0
  \quad\Longleftrightarrow\quad
  \Theta\succeq \Theta_*:=E^{\mathsf T}C^{-1}E-V^{\mathsf T}DV .
  \tag{PA6}
\]
Thus \(\Theta_*\) is the smallest admissible matrix for this head and
tail estimate in positive-semidefinite order. Its entries are enclosed
within \(3\cdot10^{-14}\) of
\[
  \begin{pmatrix}.89571767311451&-.34305656022451\
               -.34305656022451&2.85338375057265\end{pmatrix}.
\]
The rational matrix
\(\Theta=\left(\begin{smallmatrix}.896&-.343\-.343&2.854\end{smallmatrix}\right)\)
and the difference \(\Theta-\Theta_*\) are both positive definite.

For a label \(i\) use the ordered pair
\(\beta^i=(\beta_{1i},\beta_{2i})\) and its template value \(b_g^i\).
The general version of (PA4) gives
\[
  {\cal U}_\Theta(\beta)={\cal U}(\beta)+
   \sum_i(\beta^i-b_g^i)^{\mathsf T}(\Theta-10I)(\beta^i-b_g^i).
  \tag{PA7}
\]
Indeed the change in \(H\) and the opposite change of the affine price
leave the support integrand fixed. The same template and ordinarily
centered radial head are used in each component. This gives another
exact quadratic sublevel comparison at \(.920\), with the full band
join on its \(.000300\)-reserve intersection with the first rectangle.

Swapping labels 2 and 3 gives a second valid copy of (PA7). The
quadratic part is invariant under the swap. Each quadratic is
convex in the four physical coordinates. Split a box by a fixed
rational approximation to the affine equality plane of their
difference. On each side use the selected valid quadratic. This
rationalization only chooses where to use each bound. Their validity
does not depend on the exact location of their equality plane.
The vertices of each clipped box are original corners and
intersections of original edges with the plane. Directed values
at those vertices give the following bounds simultaneously on the
**whole first rectangle** \([.208,.229]\times[.106,.125]\).

| Second-head rectangle | Strict lower deficit at \(.920\) |
| --- | --- |
| \([.092,.108]\times[.044,.059]\) | \(.00048614\) |
| \([.093,.107]\times[.043,.060]\) | \(.00053818\) |

All radial and angular realizations are included. Each rectangle
joins directly over \([.892,.920]\) by the same-profile chord, and the
joint polar compressed value pays its \(10^{-6}\) error from the
listed right deficit.

## The full width support and the interval join

In the radial-angular pressure the angular Dirichlet tests are
the 18 common step templates in the same receipt. The support
maximum uses the full joint three-label width simplex at each
radius. In particular the weighted angular terms are evaluated
with the same width triple as the radial row and moment costs.
The continuum support uses exact Gaussian radial secants, the
angular moment tails, and the directional width-grid enclosure
of the signed pressure. The positive radial row cost and its
complementary lower guard both use the same schedule \(c(t)\).
The directed intercept is strictly below \(.82985343\).
This gives (PA1) by the existing signed angular secant comparison.
The quadratic and linear terms outside the intercept are bounded
on the box by the maximum over its sixteen vertices.

Circular rearrangement first bounds the ordinary stability by the
aligned-arc objective with those same widths. At \(r_0=.920\),
any point of the exact common polar probe body with these head
constraints has an ordinary realizing partition by (JP5), when
the ordinary label quotas are included among the probes. Thus its
compressed gain in (JP2) satisfies the same upper (PA1) with
the additional \(10^{-6}\) from (JP3). On the explicit box
this gives compressed gain less than \(-.000449\). In the larger transported box the gain is less than \(-.00089748\) by the same argument with (PA4).
The other finitely many probes can be retained unchanged in
that realization.

The left single-price reserve is \(.000607\) on the whole
first rectangle. The checker combines it with right reserve
\(.000300\) using the same-profile scaled Hermite chord. The
positive normalized chord surplus is greater than
\(1.0777\cdot10^{-5}\), so both the box and the indicated
sublevel give the full closed correlation band. The widths
and labelled physical moments remain fixed at both endpoints.
[Universal left ray price](THREE_CELL_D900_RECENTER_0920.md#a-single-892-price-strengthens-the-whole-ray-join)
· [Scaled same-profile chord](THREE_CELL_SCALED_HERMITE_CHORD.md).

The pilot head is checked from the deposited radial step table
by the exact Laguerre primitives, enclosing the transcendental
evaluations in Arb. The raw floating-width data and an exactly
balanced version obtained by normalization and a volume correction
in one interior ring both have all four head coordinates within
\(10^{-6}\) of the stated center. The raw scout's objective is
not used by the comparison.

[Directed checker](check_three_cell_d900_adaptive_pilot_price_0920.py)
· [Exact price and row schedule](three_cell_d900_adaptive_pilot_price_0920.json.xz)
· [Radial-angular pressure check](check_three_cell_radial_angular_price_secants.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_adaptive_pilot_price_0920.py
~~~
