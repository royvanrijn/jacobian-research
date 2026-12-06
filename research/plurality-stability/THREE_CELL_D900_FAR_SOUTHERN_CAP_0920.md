# The complete far southern cap at .920

Use the inherited positive-low D900 ray in the full first
rectangle \([.208,.229]\times[.106,.125]\), with \(x_2\ge0\),
\(y_2\le.14\), and the previous radial support inequalities.
In the [exact cap packet](three_cell_d900_far_southern_cap_0920.json.xz)
let \(n\) be the axial normal and \(h_1\) the reference head.
Every balanced width profile in the cap
\[
  n\cdot(h-h_1)\ge .096
\]
is strictly suboptimal throughout \([.892,.920]\).
The cap condition depends only on the original head.
It applies across the full first rectangle and to every
transverse tail satisfying the inherited ray constraints.

## A residual-adjusted price

Use the existing full ray price with its exact base
intercept. Write \(F=(z,A_1,A_2)\) for the radial widths
and signed sine fields and \(G\) for the price template.
The common positive radial and angular form \(R\)
from the [residual proof](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md)
gives the following comparison for a rational step
direction \(u\) and a fixed nonnegative coefficient \(s\):
\[
 S^{\rm arc}_{.920}(p)-S_{.920}(T)
 \le q(h)+\ell\cdot h+c
       -2s\langle u,RF\rangle
       +2s\langle u,RG\rangle+s^2\langle u,Ru\rangle .
\]
This follows by expanding the nonnegative square around
\(G+su\). The step direction and coefficient in the packet
come from a finite width-law fit in this cap. The replay
verifies the radial balance of that direction, its Gram
upper and the upper template pairing. All of these
coefficients apply to the same underlying width profile.

## Two rounds of directed conditional support

The packet gives a rational diagonalization
\[
  q(h)=\sum_{j=1}^{16} d_j(a_j\cdot h)^2,\qquad d_j>0 .
\]
The replay checks this matrix identity exactly.
For each axis \(a_j\) it verifies both endpoints of an
interval \([\ell_j,u_j]\) by the joint continuum support
price. Replace the square on this interval by its affine
secant \((\ell_j+u_j)a_j\cdot h-\ell_j u_j\).
This gives a linear expression in the original head
and the added residual moment. Its constant includes
the directed rounding allowance.

Any profile whose gain exceeds the required right
endpoint \(-.000300\) must satisfy the first affine
upper bound at that level. In the second round use
that bound as an additional affine condition. It
restricts both the head and the residual moment
while allowing every profile that could violate
the target. The two rounds use the same price and
step direction. The second directed upper is below
\(-.00154\). Thus the first gate excludes its entire
complement and the second upper excludes every
remaining profile in the cap.

The \(.892\) reserve \(.000607\) on the full first
rectangle and the verified \(.920\) reserve \(.000300\)
give the strict [same-profile chord](THREE_CELL_SCALED_HERMITE_CHORD.md).

## Attainment below both prior observer gates

The packet also gives a rational finite width law with
exact ordinary balance. The directed physical and
angular heads satisfy the cap and the inherited geometry,
with axial height above \(.09744\). Both previously
certified affine observer projections are negative at
this law. Refining each radial panel into survival
subpanels gives ordinary width profiles with the same
strict inequalities, as in the
[attained corridor proof](THREE_CELL_D900_POSITIVE_CORRIDOR_0920.md#a-balanced-reference-in-the-added-region).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_far_southern_cap_0920.py --full-price
