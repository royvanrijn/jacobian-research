# A second observer comparison for the low positive ray

Let \(h\) be the sixteen physical and angular width moments at rate
\(.920\), with the normalization of the [positive-ray comparison](THREE_CELL_D900_POSITIVE_RAY_HIGH_0920.md).
Let \(L_2\) be the second calibrated response of the
[shared-price residual](THREE_CELL_D900_SHARED_PRICE_RESIDUAL.md).
The directed input provides \(v\) and \(U\) such that
\[
  L_2\ge v\cdot h-U
\]
for every ordinarily balanced width profile. The inequality follows
from the directed trigonometric support bound
\(\sup(v\cdot h-L_2)\le U\) with the two ordinary balance prices.

The following entire regions of the low positive ray have strict
aligned-arc comparison throughout \([.892,.920]\). Keep the inherited
positive-ray geometry and \(y_2\le .14\).

| First physical rectangle | Required \(v\cdot h-U\) | Directed \(.920\) upper |
| --- | ---: | ---: |
| \([.208,.229]\times[.106,.114]\) | \(.0085\) | \(<-.00029290\) |
| \([.208,.229]\times[.106,.125]\) | \(.009\) | \(<-.00028935\) |

## Conditional support of a complete price

For a fixed threshold \(a\), retain the rectangle and every head
restriction together with the linear inequality \(v\cdot h\ge U+a\).
The directed support oracle with rational nonnegative multipliers
bounds the last fourteen head coordinates. Write \(z=Th\), where \(T\)
is the exact radial diagonalizing map and is the identity on the
twelve phase coordinates. The cost of the fifth price in the frozen
bank is a constant plus a linear form in \(h\) and a positive
quadratic \(\sum_i d_i z_i^2\). The coefficients use the sharpened
angular rank bounds of the positive-ray comparison.

For each enclosure \(l_i\le z_i\le u_i\), use
\[
  d_i z_i^2\le d_i(l_i+u_i)z_i-d_i l_i u_i.
\]
Enclose the rounded linear coefficients against the same box. If the
template's \(L_2\) response is bounded above by \(m\), then the
shared-price residual pays at least
\((a-m)^2/\overline Q_{22}\), since \(a>m\). Subtract this debit from
the affine price. Evaluate the resulting *single affine functional*
using the same restricted width-support problem. The combined
support retains ordinary balance, the pointwise three-label simplex,
the threshold and the correlation of the radial and phase moments.
An ellipsoid support budget for the price gradient is unnecessary.

Combine these bounds with the existing clipped \(.892\) reserves
\(.0010090\) and \(.000607\), respectively. The same-profile scaled
chord closes the bands using \(.920\) reserves \(.000200\) and
\(.000285\). The first rectangle may consequently use the lower
threshold even when the full rectangle does not.

## Attained region below the first observer gate

The exact input contains a balanced finite-width law. Its first
physical head is approximately
\((.22721503,.1060100,.11078847,.06776373)\). Its second-observer affine
lower expression exceeds \(.0118872\) and the canonical first-observer
affine expression is below \(-.26827\). The width law satisfies the
strict physical bounds. Subdivision inside each survival-coordinate
interval realizes arbitrarily close heads by ordinary radial widths,
with exact ordinary balance. The strict inequalities show that the
second-observer comparison covers ordinary profiles outside both
first-observer superlevel gates.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_southern_observer_0920.py --full-observer --full-price

[Exact observer, width law and directed witnesses](three_cell_d900_southern_observer_0920.json)
· [Clipped left endpoint](check_three_cell_d900_clipped_left_0892.py)
· [Same-profile chord](THREE_CELL_SCALED_HERMITE_CHORD.md)
