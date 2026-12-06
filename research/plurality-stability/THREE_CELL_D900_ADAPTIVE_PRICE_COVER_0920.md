# Complete D900 ray rectangle through .920

For the common physical D900 head, write the two label moment vectors as
\(\beta_a=(x_a,y_a-x_a,-y_a)\). Use the same labels at both probes.
Throughout this comparison, the first pair lies in
\([.208,.229]\times[.106,.125]\).

For every balanced width law with this first head, the aligned gain
is strictly negative throughout \([.892,.920]\), with every second
head allowed. This compares every angular realization of the width law.

The new cover of the second-head rectangle
\([0,.184]\times[-.160,.140]\) has the following directed bounds.
The two smaller subregions with stronger bounds in the replay are
included in the lower positive strip.

| Second-head region | Complete cells or boxes | Upper bound on the aligned gain at .920 |
| --- | ---: | ---: |
| \([0,.184]\times[.056,.140]\) | 966 | \(-.00047782\) |
| \([0,.184]\times[.008,.056]\) | 552 | \(-.00069271\) |
| \([.004,.184]\times[0,.008]\) | 90 | \(-.00120143\) |
| \([0,.004]\times[0,.008]\) | 1 | \(-.0129345\) |
| \([0,.184]\times[-.036,0]\) | 414 | \(-.00054446\) |
| \([0,.184]\times[-.160,-.036]\) | 6 | \(-.0014999\) |

The directed two-probe support check gives \(x_2<.18334957\) and
\(y_2>-.159914654\) on this first rectangle for every balanced width
law. The [complete negative ray](THREE_CELL_D900_NEGATIVE_RAY_COMPLETE_0920.md)
covers \(x_2\le0\), and the
[existing high positive-ray comparison](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md)
covers \(x_2\ge0,\ y_2\ge.14\). Together the comparisons exhaust the
second head for the full first rectangle and all rates in the band.

## A shared quadratic form for the price interpolation

Each of the eighteen prices uses the same variable radial diagonal
\(c(t)\) and the same exact radial step endpoints from the
[adaptive pilot proof](THREE_CELL_D900_ADAPTIVE_PILOT_PRICE_0920.md).
The directed checks use the full width simplex at every radius.
The completion retains the radial variance and the first eighteen
angular Dirichlet forms on the same triple of width functions.

Let \(D_-\) denote the sharp positive radial row in the pilot proof,
\(\epsilon\) its radial tail cap, and \(K_{0,N}\) its degree-64 Laguerre
head. For a common outer penalty use

\[
\Theta=
\begin{pmatrix}
.896&-.343\
-.343&2.854
\end{pmatrix},
\qquad
H=(c-\epsilon)D_- - K_{0,N}+\Phi^*\Theta\Phi .
\]

Here \(\Phi\) maps a single width perturbation to its two physical
probe coordinates. The pilot checker gives a strict Schur test for
this rational matrix on the balanced radial space. The native
penalties are either \(3I\) or \(\Theta\).

For a price with native penalty \(\Theta_j\) and exact radial template
\(g_j\), write \(b_j=\Phi g_j\) label by label. The completion
transports its checked upper to the common penalty by adding
\(\sum_i(\beta_i-b_{j,i})^{\mathsf T}(\Theta-\Theta_j)(\beta_i-b_{j,i})\).
This follows by expanding the radial tangent. The constant changes
by the quadratic in \(b_j\), the linear price changes by
\(-2(\Theta-\Theta_j)b_j\), and the quadratic coefficient changes to
\(\Theta\). The pointwise support integral is identical.

Let \({\cal U}_j(\beta)\) be the transported upper and \(G_j\) its
combined radial and angular template. Expanding the quadratic forms
shows that \({\cal U}_j\) bounds the aligned gain plus the nonnegative
residual \(\|F-G_j\|^2\), where \(F\) consists of the centered widths
and the eighteen sine fields. For \(0\le \lambda\le1\), multiply the
two complete inequalities by \(1-\lambda\) and \(\lambda\).
The quadratic variance identity then gives an upper on the aligned
gain:

\[
(1-\lambda){\cal U}_i(\beta)+\lambda{\cal U}_j(\beta)
-\lambda(1-\lambda)\|G_i-G_j\|^2 .
\tag{APC1}
\]

The omitted residual around the interpolated template is
nonnegative. In particular the loss in (APC1) is compatible with all
three labels and the common radial and angular width functions.
A simultaneous permutation of a template's label coordinates and
linear price gives another admissible price with the same intercept.

For the radial part of the template distance the replay integrates
\((c-\epsilon)D_-|g_i-g_j|^2\) by incomplete Gamma primitives and
uses the exact Laguerre head and probe integrals for the other two
terms of \(H\). For angular mode \(m\) it keeps the nonnegative variance
terms through polar degree 186. If \(w_{n,k}\) are the exact Gamma
masses of the common intervals under the tilt for polar degree
\(n\), with normalized row coefficient \(d_{n,m}\), the lower norm
used in the mixed comparison is the sum over retained \(m,n\) of

\[
d_{n,m}
\left[
\sum_k w_{n,k}|u_{m,k}|^2
-\left|\sum_k w_{n,k}u_{m,k}\right|^2
\right],
\]

where \(u_m\) is the difference of the two stored step tests.
Omitting the remaining positive variances decreases the template
distance, which is the safe direction in (APC1).

## Exhaustive second-head cover

The upper strips and two strips across zero use grids of spacing
\(.004\). Each cell uses a fixed price or a fixed dyadic mixture of
compatible prices. The cell may apply a common permutation to
every price in its mixture, which leaves all the template distances
unchanged. The small box at the origin and the six southern boxes
each use one native price on the full box. For a finite
probability vector \(\lambda\), the variance identity gives the upper

\[
\sum_j \lambda_j {\cal U}_j(\beta)
-\sum_{i<j}\lambda_i\lambda_j\|G_i-G_j\|^2 .
\tag{APC2}
\]

The omitted residual around \(\sum_j\lambda_jG_j\) is nonnegative. The
identity uses the same positive radial and angular forms in every term.

The replay recomputes all eighteen continuum upper intercepts with
Gaussian radial secants, width curvature, angular tails and the
directed radial residual. It also recomputes the needed pairwise
distances and checks the transported pressure at all sixteen physical
vertices of each cell, including the four first-head corners. Each
pressure has the same positive quadratic part \(\Theta\), so its vertex
upper holds throughout the cell. Every cell of each rectangle has a
verified pressure witness. Numerical fits choose the templates and
proposed witnesses. Their objective values play no role in the upper
bound.

Circular rearrangement applies to the actual angular sections with
the same widths. At the endpoint the bounds also apply to any
exact common polar realization from
[JP5](THREE_CELL_JOINT_POLAR_INTERPOLATION.md), with the
\(10^{-6}\) tail allowance from (JP3) when reading the compressed
objective. For the interval join the full first rectangle already
has the rate-\(.892\) reserve \(.000607\). All cells have
endpoint reserve greater than \(.000300\), so the scaled same-profile
chord gives positive normalized surplus above
\(1.0777\cdot10^{-5}\).
[Left endpoint reserve](THREE_CELL_D900_RECENTER_0920.md#a-single-892-price-strengthens-the-whole-ray-join)
· [Scaled correlation chord](THREE_CELL_SCALED_HERMITE_CHORD.md).

## Scope in the global proof

This closes the complete first-head ray rectangle in the
[.920 checkpoint](THREE_CELL_COVERAGE.md#the-920-checkpoint).
The other first heads still require the comparisons or reductions
listed in that ledger. At \(.920\) both inherited ray bounds have
deficit greater than \(.000900\). Thus the minimum of the proofs'
endpoint reserves gives a joint polar compressed gain upper
\(-.00047682\) on the entire first rectangle, after paying the
\(10^{-6}\) value error.

[Directed checker](check_three_cell_d900_adaptive_price_cover_0920.py)
· [Exact price and cell witnesses](three_cell_d900_adaptive_price_cover_0920.json.xz).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_adaptive_price_cover_0920.py --jobs 4
~~~
