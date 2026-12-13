# A fixed-price obstruction on the lower side of the \(.125\) D900 strip

The exact halfspaces for the shared D900 moments do not improve
the fixed-price comparison on the 18 outstanding products in the
\([.120,.125]\) scout. This refers to the selected whole-product
witness on each of these 18 products and to the existing sixteen
priced support directions. The [simultaneous comparison SP92](THREE_CELL_D900_SIGNED_BAND_0920.md)
uses new prices and covers the entire scout, including all 18 products.
The earlier obstruction concerns the frozen prices only.
[Proved upper strip](THREE_CELL_D900_FAR_WEST_125_0920.md).

## Joint geometry on the flagged products

For a conditional support row write
\(v\cdot\beta_2^{\mathrm{coord}}-\eta\cdot
\beta_1^{\mathrm{coord}}\le b\), using the \((x_a,y_a)\) coordinates.
The product construction replaces its dependence on the first
point by \(\max_P\eta\cdot(x_1,y_1)\). The replay verifies the
original priced support integrals and then evaluates each original
joint affine row on all exact vertices of the full product. Every
omitted row has slack greater than \(.14558\) on every tested
product. Thus restoring them leaves the product polytope unchanged.
The two original roots cover each first-head polygon exactly.
On the root-clipped products, the minimum retained RF1
slack exceeds \(.73798\).
[Shared priced support](THREE_CELL_D900_LOWER_JOIN_0920.md).

The replay uses the continuum prices and the left endpoint bank
of the completed \(.125\) program. It retains the common radial
and angular Gram correction for every mixture. The largest
directed charged upper among the 18 frozen witnesses is below
\(.001747493\), attained at the product numbered 2880 in the
scout. This upper is positive and proves no exclusion.

## A point on the actual joint moment body

The receipt also contains an exactly balanced rational width law
on Gaussian radial panels. The ordinary realization uses
consecutive arcs in fixed label order. Its shared head lies strictly
inside tile 2880 and has the directed enclosures
\[
  (x_1,y_1,x_2,y_2)\simeq
  (.069147319648,\ .120002442552,\ .047994130870,\ .060005868635).
\]
The same common price evaluated on this actual realization gives
a raw right upper expression exceeding \(.0016433\) and a charged
upper expression exceeding \(.0017452\). Thus even exact knowledge
of the realizable four-coordinate moment body cannot make this
fixed price certify the tile. The obstruction is already present
at the right endpoint, before adding the interval debit.

The realized width law has aligned gain below \(-.22062\)
at \(.920\), with a directed evaluation through polar order 96
and tail at most \((1+.920)\,.920^{97}\). The tail follows
from the circle Parseval identity and Jensen for the Gamma
radial tilts. The fixed price therefore overestimates this
realized width law. Every width in the
receipt is below \(.735\), so every alternating selection in (AS9)
has impurity at least \(.265M\). Its covariance gain is at most
\(M/2\) by the Markov row bound. This witness cannot be excluded
by the AS9 shell test alone.
[Alternating-shell inequality](THREE_CELL_AUXILIARY_SHELL_BACKTRACKING.md#a-linear-width-constraint-for-actual-maximizers).

[Exact benchmark inputs](three_cell_d900_far_west_120_joint_benchmark_0920.json)
· [Directed checker](check_three_cell_d900_far_west_120_joint_benchmark_0920.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_far_west_120_joint_benchmark_0920.py --replay-left
~~~
