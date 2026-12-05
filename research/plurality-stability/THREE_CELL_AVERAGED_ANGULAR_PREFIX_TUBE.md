# Averaged angular prefixes and a moderate radial tube at correlation .95

Let \(p(t)\) be the circular widths of a planar three-cell partition,
with \(t=|z|^2/2\), radial law \(d\nu(t)=e^{-t}dt\) and radial quantile
\(u=1-e^{-t}\). Let \(I_1,I_2,I_3\) correspond to the quantile intervals
\([1,5]/48,[5,9]/48,[9,13]/48\), each of mass \(\omega=1/12\).
Each region contains four equal-mass fine annuli. Write
\(S_r^{\mathrm{arc}}(p)\) for the full independently centered-arc
comparison, with no angular compatibility requirement.

The [reference input](three_cell_average_angular_gram.json) gives
three profiles \(p^\circ\) on the 12 fine annuli, taken from the
0, 30 and 60 degree moderate AP7 trials. Given any actual widths on
these annuli, define
\[
 e=\max_J\left\|\mathbb E_\nu[p\mid J]-p^\circ_J\right\|_1,\qquad
 V_{\rm core}=\sum_{a=1}^3
       \mathbb E_\nu[|p(t)-p^\circ(t)|^2\mid I_a],
\]
where \(J\) ranges over the 12 fine annuli. Across
\(r\in[.9488,.95032]\), the bounds \(e\le 1/1000\) and
\(V_{\rm core}\le 1/5000\) imply the following strict lower bounds on
\(S_r^{\mathrm{arc}}(p)-S_r(A)\).

| Reference direction | At the reference on the 12 fine annuli, \(r=.95\) | Across the band and the stated width neighborhood |
| --- | ---: | ---: |
| 0 degrees | .000141 | .000084 |
| 30 degrees | .000144 | .000081 |
| 60 degrees | .000216 | .000136 |

Widths at other radii are unrestricted in this angular comparison.
The estimates apply to arbitrary angular assignments, including
fractional assignments.

## Pairwise extraction on whole radial windows

Use the [inner angular Gram construction](THREE_CELL_INNER_ANGULAR_GRAM.md)
with 24 angular samples. In the proof of its monotone extraction,
first minimize \(-\partial_\theta K_{r_0}(x,y,\theta)\) over the
four radial corners of \(I_a\times I_b\) at each angular grid point,
with \(r_0=.95\) and \(x=\sqrt t,y=\sqrt s\).
For a fixed \(\theta\in(0,\pi)\) its logarithm is separately
concave in the two positive radii, since its pure second derivatives
are \(-1/x^2-2r_0^2/(1-r_0^2)\) and
\(-1/y^2-2r_0^2/(1-r_0^2)\). For fixed radii the derivative magnitude
has no interior minimum on an angular interval, as in the
original extraction. Hence the smaller of the two angular endpoint
corner minima is a lower bound everywhere in the product cell.
Multiplying it by the angular mesh length gives the drop of the
fixed extracted piecewise-linear kernel \(k_{ab}\).

For varying \(r\), put \(d=1-r^2,\ d_0=1-r_0^2\) and let \(X\) bound
all radii appearing in the three regions in the \(x=\sqrt t\)
coordinate. A lower bound on the derivative ratio to the anchor
kernel at the same pair of radii is
\[
 \eta\le \frac{rd_0^2}{r_0d^2}
 \exp\left[-X^2\left(
       2|r^2/d-r_0^2/d_0|+|2r/d-2r_0/d_0|
                         \right)\right].
\]
This follows by comparing their Gaussian radial factors and the
quantity multiplying \(\cos\theta\). Thus the remainder
\(K_r-\eta k_{ab}\) is nonnegative and nonincreasing in angular
distance for all radii in the cell. The checker verifies a common
\(\eta>.7091\) throughout \([.9488,.95032]\).

## Retaining the averaged prefix of the actual widths

Take the radial conditional average of each angular assignment in
each \(I_a\). The three fractional circle assignments obtained in
this way have the common Fourier Gram and zero-frequency matrix
described in the [inner angular Gram construction](THREE_CELL_INNER_ANGULAR_GRAM.md).
Their zero-frequency widths are the conditional means
\(q_a=\mathbb E_\nu[p\mid I_a]\).

The prefix constraints on this Gram are sharper than those obtained
by applying circular rearrangement after radial averaging. Write
\(P_j(p,q)\) for the centered-arc pairing against the tent
interpolant of the angular prefix \(1_{\{|\ell|\le j\}}\).
For each pair \(I_a,I_b\) and each label, the valid upper bound on
the actual angular prefix of the averaged assignments is
\[
 \mathbb E_{t\in I_a,\ s\in I_b}P_j(p_i(t),p_i(s)).
 \tag{AW1}
\]
Indeed the prefix functional is bilinear in the assignments, so
radial averaging is equivalent to averaging the original angular
pairings over independent radii. Apply circular rearrangement to
each of these pairings. This argument includes \(a=b\) with two
independent radii. It holds for arbitrary measurable width and
angular variation inside the regions.

A dual certificate for the extracted kernel now gives a lower
bound on the difference between the extracted aligned and actual
energies at the original widths. The bound is the average, over
each radial block, of the centered-arc pairing against the signed
kernel formed by subtracting the prefix prices from \(k_{ab}\),
less the affine and quadratic terms in \(q=(q_1,q_2,q_3)\) from
the common Gram. The block at \(a\ne b\) is counted twice. The
frequency residual is charged entrywise as in the inner Gram
proof. All multipliers are rational, with positive
semidefinite multipliers given as sums of rational squares.

For the exact reference, (AW1) is the equally weighted average
over all 16 pairs of fine annuli for each pair of regions.
For a varying width, expand the *signed* arc pairings at the
reference of each fine pair before averaging. A signed
piecewise-linear kernel of absolute maximum \(M\) has arc
second-order remainder at most
\(M(\delta p_i^2+\delta q_i^2)/2\) in absolute value, by the
centered-arc primitive identity. The linear Taylor terms depend
only on the fine conditional means. The coarse quadratic terms
are centered on both label indices, as in the inner Gram proof.
The [checker](check_three_cell_average_angular_gram.py) therefore
bounds the departure from the reference by
\[
 c_1 e+c_2 e^2+c_3 V_{\rm core}
\]
with explicit directed positive constants. Multiply by
\(\eta\omega^2\) after subtracting this allowance. The difference
between full aligned and actual agreement has at least this loss
because its angular kernel remainder has a valid independent-arc
comparison.

A positive deduction relative to the original width profile cannot
follow from annular mean widths alone. For any of the stated
means, within each \(I_a\) split the radial variable into three
pure-label sets in those proportions. On the complement take
the fixed width vector
\((b-\omega\sum_a q_a)/(1-3\omega)\) with \(b=(1/3,1/3,1/3)\)
and use the same consecutive arcs at all those radii. That vector
is feasible for the listed references. The partition is balanced.
Pairs involving a pure radial slice have angle-independent
agreement. The other pairs are already aligned. Thus the full
actual and aligned objectives agree on this example. The example
does not assert competitiveness with the simplex. It shows why
the averaged prefix input or a width-variation restriction
matters for a deduction from the full aligned objective.

## A strict comparison on the 60 degree tube

Let \(p^*\) and \(D_i\) be the symmetric 48-annulus reference and
positive weights in the [radial input](three_cell_average_angular_tube.json).
The widths have ordinary Gaussian balance. Use the fixed physical
AP7 probe \(\varphi\) at \(r_0=.95\), and set
\[
 \beta_3=\int\varphi(t)(p_3(t)-1/3)\,d\nu(t),\qquad
 V_D=\sum_i\int D_i(t)|p_i(t)-p^*_i(t)|^2\,d\nu(t).
\]
Throughout \(r\in[.949999,.950001]\) a balanced partition has
stability below the simplex value by more than \(.000028\) if
\[
 \beta_3\le-.0653,\qquad V_D\le.0016,
\]
and its 12 fine-region conditional mean errors relative to \(p^*\)
are at most \(49/50000\) in \(L^1\), with sum of the three conditional
squared discrepancies at most \(19/100000\). There is no
pointwise restriction on widths or angular shape.

Apply the [moderate radial moment tube comparison](THREE_CELL_MODERATE_RADIAL_MOMENT_TUBE.md)
at rate \(r_0\) using this reference, the volume price
\(-40163/10^6\), and the probe price \(11728/10^5\).
For this symmetric reference the pressure acts on the spectator
difference, allowing the clipping at zero width in that argument.
The [directed tube checker](check_three_cell_average_angular_tube.py)
verifies the radial curvature rows, the reference aligned
deficit, and the same weighted residual estimate. It obtains
an aligned upper bound \(<.000151\) relative to the simplex.
The exact signed upper expression from that comparison is positive
at \(V_D=.0016\) and \(\beta_3=-.0653\).
The reference rounding differences on the fine annuli fit inside
the angular allowances by the triangle inequality. The anchor
angular check then subtracts more than \(.000192\) from
the bound using the full independently aligned comparator.

Finally the Hermite series implies that the stability and its
simplex counterpart each have derivative in
\([0,(2/3)/(1-\bar r)]\) on the band with \(\bar r=.950001\).
The difference of the two derivative values has absolute value
at most that same upper bound. This transports the comparison
from the anchor and leaves the stated strict margin.

Replay from the repository root.

    .venv/bin/python -B research/plurality-stability/check_three_cell_average_angular_gram.py
    .venv/bin/python -B research/plurality-stability/check_three_cell_average_angular_gram.py --region
    .venv/bin/python -B research/plurality-stability/check_three_cell_average_angular_tube.py
