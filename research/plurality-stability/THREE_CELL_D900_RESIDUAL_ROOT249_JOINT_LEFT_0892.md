# Joint .892 endpoint prices in residual root 249

Use the two fixed physical D900 probes and the common label order
from the joint moment comparison. Write the two heads as
\(\beta_a=(x_a,y_a-x_a,-y_a)\). The following upper bounds at .892
hold for every measurable Gaussian-balanced width law with moments
in the indicated Cartesian product. The first rectangle in each row
is intersected with \(y_1\ge x_1/2\). The second rectangle retains
the same label order.

| First head \(x_1\) | First head \(y_1\) | Second head \(x_2\) | Second head \(y_2\) | Gain upper at .892 |
| --- | --- | --- | --- | --- |
| \([193/1500,2/15]\) | \([.062,1051/15000]\) | \([.03,.04]\) | \([0,.01]\) | \(-.0014473\) |
| \([193/1500,2/15]\) | \([.062,293/3750]\) | \([.02,.05]\) | \([0,.03]\) | \(-.0007526\) |
| \([.124,.138]\) | \([.062,293/3750]\) | \([.02,.05]\) | \([0,.04]\) | \(-.0005625\) |
| \([.124,.138]\) | \([293/3750,.0862]\) | \([.04,.06]\) | \([.02,.04]\) | \(-.0005196\) |
| \([.124,.138]\) | \([293/3750,.0862]\) | \([.06,.07]\) | \([.025,.05]\) | \(-.0003136\) |
| \([.124,.138]\) | \([293/3750,.0862]\) | \([.07,.08]\) | \([.03,.06]\) | \(-.0002618\) |

The directed radial completion uses the fine sharp angular row scaled
by \(4/5\), 64 Laguerre modes, the squared radial tail cap
\(52387/10^{10}\), and one positive definite two-probe penalty
matrix. Each price has a separate exactly centered and balanced
radial template. The weighted radial completion keeps the off-diagonal
probe term. Directed signed angular secant pricing certifies the
constant part against the full three-label simplex. The sum of that
constant, the linear head price and the positive semidefinite quadratic
form is convex jointly in the two heads. The checker evaluates it at
every vertex of the exact product and charges the \(10^{-6}\) polar
value allowance.
[Two-probe residual completion](THREE_CELL_D900_JOINT_MOMENT_0920.md).

For a correlation join requiring a separate .920 endpoint bound,
the same-profile scaled squared-rate chord charges at most
\(.000013345\), \(.000186273\), \(.000294281\), \(.000324970\),
\(.000521320\) and \(.000589522\) on the six rows respectively.
These are uniform debits over the stated products. The checker also
makes the convex left endpoint functions available for sharper
vertex-wise debits.

[Exact witnesses](three_cell_d900_residual_root249_joint_left_0892.json.xz)
· [Directed checker](check_three_cell_d900_residual_root249_joint_left_0892.py).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_residual_root249_joint_left_0892.py
~~~
