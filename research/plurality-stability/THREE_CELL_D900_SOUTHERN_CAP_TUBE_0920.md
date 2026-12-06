# Southern cap comparisons at .920

For the order-186 D900 head \(b=(x_1,y_1,h)\), use the
fourteen-coordinate tail form \(Q_\perp\) from the
[interpolated price comparison](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md).
The head is evaluated at \(.920\) and kept fixed across the
correlation comparison. Assume
\[
  (x_1,y_1)\in[.208,.229]\times[.106,.114],
  \qquad x_2\ge0,\quad y_2\le.14,\quad 5x_2/9-y_2\le.230.
\]
Let \(c,n\) be the rational reference center and normal in
the exact input. Define
\[
  s=n\cdot(h-c),\qquad
  d=\frac{Q_\perp^{-1}n}{n^{\mathsf T}Q_\perp^{-1}n},\qquad
  w=h-c-sd .
\]
These definitions give \(n\cdot w=0\) exactly.

A balanced profile in the stated first-head rectangle has strict
aligned-arc deficit throughout \([.892,.920]\) if it belongs to
any one of the following regions. The radius is affine in \(s\)
within each row and the condition is \(w^{\mathsf T}Q_\perp w\le r(s)^2\).

| Axial interval | Radius at endpoints | Directed upper bound on the .920 gain |
| --- | --- | --- |
| \([.069,.083]\) | .050, .055 | \(-.00068518\) |
| \([.083,.093]\) | .055, .060 | \(-.00031758\) |
| \([.093,.103366]\) | .070, .120 | \(-.00095444\) |

An independent directed linear support computation bounds
\(s<.1033659717\) on the complete first-head rectangle with the
stated constraints on \(x_2,y_2\). Thus the displayed axial
intervals exhaust the range \(s\ge.069\). Each slice uses the
specified transverse radius.

## Orthogonal support and interpolation

At a fixed axial center \(c+sd\) and a corner of the first
rectangle, write the endpoint price as
\(I+\ell\cdot b+q(b)\) and let \(g\) be its tail gradient.
For every rational \(\mu\), the exact orthogonality identity
gives
\[
 g\cdot w=(g-\mu n)\cdot w
   \le r(s)\sqrt{(g-\mu n)^{\mathsf T}Q_\perp^{-1}(g-\mu n)}.
\]
The remaining tail quadratic contributes at most \(r(s)^2\).
The selected rational \(\mu\) may have either sign.

For a segment, let \(b_0,b_1\) be the two axial centers with
the same fixed first corner and write \(D=b_1-b_0\).
The endpoint price templates share the positive radial and
angular residual form \(R\) and the outside quadratic \(q\).
Their interpolated bound at \((1-\lambda)b_0+\lambda b_1\)
has correction \(\lambda(1-\lambda)K\), with
\[
 K=-q(D)-(\ell_1-\ell_0)\cdot D
      -\langle G_1-G_0,R(G_1-G_0)\rangle.
\]
The residual term follows from convexity of the pointwise
price integral and the identity for the squared norm of the
interpolated template \(G_\lambda\). This is the same
common-residual interpolation used by the
[earlier corridor proof](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md).

Interpolate the two rational multipliers. The projected
gradient is affine in \(\lambda\), so its dual norm is
bounded by the linear interpolation of the endpoint
norms. Adding the affine-radius support terms therefore
gives a quadratic upper bound in \(\lambda\). The replay
checks both endpoints and the interior vertex if it can
maximize. Convexity at fixed tail head extends the
four first-corner bounds to the entire first rectangle.

The axial ceiling uses the [compatible head support
oracle](check_three_cell_d900_rank_low_classifier_0920.py).
For any feasible head, subtract the seven first- and
second-probe inequalities with the nonnegative
multipliers in the packet, then bound the remaining
linear functional by the priced width-triangle support.
The mass prices are valid by exact ordinary balance.

At \(.892\) the [southern first-box
replay](check_three_cell_d900_clipped_left_0892.py)
supplies deficit \(.0010090\).
At \(.920\) all three tubes supply deficit \(.000300\).
The directed same-profile chord pays the full interval
with positive surplus.

## Attained region

The packet contains an exact rational balanced width
law on the quantile panels. Its first two probe pairs are
approximately \((.208656219,.106593719)\) and
\((.047173618,.052333240)\). Its axial coordinate lies
in \((.09744,.09745)\), and its transverse squared norm
is below \(.002128\), strictly within the third tube.

The old full-first-box upper-right squared distance is
above \(.01162\) against radius squared \(.00459\).
The squared distance to a center of the previous
[southern moving corridor](THREE_CELL_D900_SOUTHERN_DIRECTIONAL_0920.md)
exceeds that corridor's squared radius by more than
\(.00251\) at every interpolation fraction. The old
observer margin is below \(-.90\), and both of the
upper-right projected-residual ratios are negative.

A second exact balanced law has first two probe pairs approximately
\((.226620507,.106212304)\) and \((.093712346,.062447389)\).
Its axial coordinate lies in \((.08527,.08528)\) below the
[separate far cap](check_three_cell_d900_far_southern_cap_0920.py)
at \(.096\). The transverse squared norm is below \(.000180\),
strictly within the second tube. The older upper-right
squared distance exceeds \(.00745\). Its moving southern margin
exceeds \(.00015\) and its first coordinate is below the
southeastern corridor. The first observer margin is below
\(-.45\), and the [second observer expression](THREE_CELL_D900_SOUTHERN_OBSERVER_0920.md)
is below \(-.0103\). Both projected-residual ratios are negative.

For ordinary widths, subdivide each panel into equal
blocks in survival coordinates and repeat the rational
law in each block. This preserves Gaussian balance
exactly. All sixteen probe integrals converge to those
of the finite law by approximation of each integrable
test by its block averages. The strict geometric
inequalities therefore also hold for ordinary widths.

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_southern_cap_tube_0920.py --full-prices

[Exact prices, direction and width law](three_cell_d900_southern_cap_tube_0920.json.xz)
· [Checker](check_three_cell_d900_southern_cap_tube_0920.py)
· [Piecewise scaled chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
