# Head-only gates from two shared residual moments at .920

For the ten signed .920 prices, let \(F=(z,A_1,A_2)\),
\(G_j=(g_j,\psi_{1,j},\psi_{2,j})\), and
\(R=R_0\oplus R_1\oplus R_2\) be the common positive residual forms
from [the retained-residual comparison](THREE_CELL_D900_POSITIVE_RADIAL_RESIDUAL_0920.md).
All label components refer to one balanced measurable width profile.
The radial part uses the exact lower row of the price integral.
An outer bound \(U_j(h)\) at the sixteen-coordinate head \(h\) gives
\[
  S^{\rm arc}_{.920}(p)-S_{.920}(T)
  \le U_j(h)-\langle F-G_j,R(F-G_j)\rangle .
\]
This form keeps the adjustment of the angular rank squares already
used in \(U_j\).

## A common directed Gram bound

Fix the two step directions \(u^1,u^2\) in
[the exact input](three_cell_d900_shared_price_residual_inputs.json).
Their radial components have ordinary mean zero.
Let \(L_a=\langle u^a,RF\rangle\),
\(m_{j,a}=\langle u^a,RG_j\rangle\), and
\(C_{ab}=\langle u^a,Ru^b\rangle\).
For every \(s\in\mathbb R^2\), positivity of the square around
\(G_j+\sum_a s_a u^a\) gives
\[
  S^{\rm arc}_{.920}(p)-S_{.920}(T)
  \le U_j(h)-2s^{\mathsf T}(L-m_j)+s^{\mathsf T} C s .
  \tag{OG1}
\]
The two observations and their Gram matrix serve all ten prices.

The [Gram replay](check_three_cell_d900_shared_price_residual.py)
computes the radial terms by incomplete Gamma and Laguerre
antiderivatives. It truncates the polar terms at order 198.
For the omitted angular kernels the bilinear pairing equals
one half the integral of the product of the two differences.
Its absolute value is bounded by the omitted kernel mass
times twice the product of the component sup norms, summed
over labels. The norm tail is nonnegative. Polarization in
\(u^1\pm u^2\) gives an interval for \(C_{12}\). Taking its
midpoint and adding its radius to both diagonal uppers gives
a diagonally dominant positive correction. The exact
[Gram and price-center intervals](three_cell_d900_shared_price_residual_enclosures.json)
are used in the replay.

## Continuum support on the augmented head

The [support evaluator](check_three_cell_d900_joint_observer_support.py)
bounds any linear price on \((h,L_1,L_2)\) with an ordinary
balance multiplier. It uses the common refinement of the radial
step tests and of the lower row. The radial part of \(R_0 u^a\)
is an affine function of \(\sqrt t\) on each panel, plus a
Laguerre polynomial. The polynomial coefficient rounding is
charged by ordinary Laguerre orthogonality and
\(\int |z|^2\,d\nu\le2/3\).
For each angular part, the finite response is a linear combination
of the gamma densities and the centered rank response. The
coefficients use the exact finite-row mean and the moments of
the corresponding step direction.

With widths fixed, integrate the linear interpolation of
the response in \(\sqrt t\) and bound its second derivative
on each panel. Use the same triangular width grid at each
endpoint to maximize over all three widths jointly.
The width interpolation error for a coefficient \(a_{mi}(t)\)
multiplying the \(m\)-th centered sine is bounded by
\((m\pi)^2|a_{mi}(t)|/(8\,\mathrm{mesh}^2)\).
The replay uses the smaller of the global coefficient bound
and the integrated absolute-value bound from the two
endpoints and the second derivative. It charges the radial
cutoff and the omitted polar tail separately.
Thus the bound applies to the actual continuum profile,
with the two observations sharing every width used in the
original head.

## Two enlarged ellipsoid cuts depending only on the head

The [head-gate replay](check_three_cell_d900_observer_head_gate_0920.py)
checks the exact support inequality \(v\cdot h-L_1\le B\).
Here \(v\) is the dyadic vector reconstructed from the signed
axis multipliers in the [gate packet](three_cell_d900_observer_head_gate_0920.json).
The fixed offset is \(B=7015024113923/4398046511104\), the
upward-rounded dyadic support from that replay. In particular both the head coefficients and
the offset have an explicit directed construction that uses
no numeric width-law optimization.

On \(v\cdot h\ge B+.0124\), every profile satisfies \(L_1\ge.0124\).
The relevant price centers satisfy \(m_{j,1}<.0124\).
Taking a positive coefficient along \(u^1\) in (OG1) therefore
charges at least
\[
  \frac{(.0124-m^+_{j,1})^2}{\,\overline C_{11}\,}.
\]
This low-dimensional condition is entirely on the original head.
The replay verifies the following ellipsoid cuts around the
[upper-right centers](THREE_CELL_D900_POSITIVE_UPPER_RIGHT_0920.md).

| First physical rectangle | Squared tail radius | Directed .920 gain upper | Sufficient .920 deficit |
| --- | ---: | ---: | ---: |
| \([.208,.229]\times[.106,.125]\) | .0082 | \(-.00056796\) | .000300 |
| \([.227,.229]\times[.124,.125]\) | .0095 | \(-.00042342\) | .000100 |

The finite balanced reference law satisfies the head plane
strictly. The endpoint comparison uses the \(.892\) reserves
and the same-profile squared-rate chord, so both cuts hold
throughout \([.892,.920]\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_observer_head_gate_0920.py --full-price
