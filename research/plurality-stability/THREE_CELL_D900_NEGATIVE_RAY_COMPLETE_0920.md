# Complete comparison on the negative D900 ray through .920

For every balanced measurable width profile whose two physical
probe coordinates at \(.920\) satisfy
\[
 (x_1,y_1)\in[.208,.229]\times[.106,.125],\qquad x_2\le0,
\]
the independently aligned-arc value is strictly below the
three-sector simplex value throughout \([.892,.920]\).
The same profile is tested at both endpoints. Since the aligned
value bounds every angular realization, the conclusion also
holds for ordinary planar partitions with these widths.
The comparison covers arbitrary phase coordinates in the
specified physical region.

## Unconditional support inequalities from the price duals

Write \(b\in\mathbb R^{16}\) for the normalized head and let
\(b=\int h(t,p(t))\,d\nu(t)\), with \(p(t)\) in the width
triangle and \(\int p\,d\nu=(1,1,1)/3\).
Every directed support computation may use a balance price
\(\xi\) to prove an unconditional bound
\[
 a\cdot b\le
 \int\max_{p\in\Delta_3}
       [a\cdot h(t,p)-\xi\cdot(p-(1,1,1)/3)]\,d\nu(t).
                                                               \tag{NB1}
\]
For a direction \(v\) that originally used constraints
\(Ab\le k\) and nonnegative multipliers \(\lambda\), take
\(a=v-A^{\mathsf T}\lambda\). The right side in (NB1) gives a
valid plane for the full attainable head set. The original
constraints contribute only when explaining the choice of
\(a\). The verifier proves every used plane directly over
the continuum width triangle by the same Gaussian support
integrals as in the [original comparison](THREE_CELL_D900_RANK_RAY_0920.md).
Thus all these planes can be used jointly on every leaf and
in other head regions at this rate and normalization.

## Contraction on the potentially adverse set

Let \(z=Ab\) now denote the verified rational diagonal
coordinates for the quadratic. Enclose the aligned gain above
by \(Q(z)=C+\ell\cdot z+\sum_jd_j z_j^2\), using the
[sharper angular rank prices](THREE_CELL_ANGULAR_RADIAL_RANK_CAP.md).
The constant includes the directed price intercept and a
uniform upper bound for the template rounding charge on the
given leaf. For a coordinate box \(l\le z\le u\), the
coordinate secants give
\[
 Q(z)\le S(z)=C-\sum_jd_jl_ju_j+
                 \sum_j(\ell_j+d_j(l_j+u_j))z_j.
\]
To prove \(Q(z)<-B\) for \(B=.000900\), retain the new
halfspace \(S(z)\ge-B\). Any head violating the desired
upper bound necessarily lies in that halfspace.

Use the unconditional Gaussian support planes, the initial
physical constraints and all retained halfspaces to bound
each selected coordinate. For any proposed nonnegative
multipliers \(m_i\) certifying a direction \(v\) against
the inequalities \(a_i\cdot z\le c_i\), the verifier computes
\[
 v\cdot z\le \sum_i m_ic_i+
        \sum_j\max(l_j r_j,u_j r_j),
 \qquad r=v-\sum_i m_i a_i .
\]
This encloses the residual after rounding the multipliers,
using only the current rational coordinate bounds. The
result contracts the coordinate box on the potentially
adverse set. Reapply the same argument with its smaller
secants and retain all previously proved guards. Every
step follows from the supposition \(Q(z)\ge-B\); the final
strict affine upper contradicts it. This proof uses neither
the reported optimality of the finite LPs nor feasibility of
their sampled width bodies.

## Complete region and interval join

The original rational bisection verifies 442 leaves coming
from the full negative-ray head region. The [common sharper
price](THREE_CELL_D900_RANK_RAY_0920.md) covers 209 of these
using the original individual supports. The collection of
Gaussian support planes and the contraction above covers
230 further leaves. The [joint angular polygons](THREE_CELL_D900_JOINT_ANGULAR_PAIR_ENVELOPES_0920.md)
cover the final three, with IDs 466, 513 and 514. The
checker reconstructs and compares the sets of leaf indices
and requires an empty complement.

Every verified right deficit exceeds \(.000900\). The
[directed left reserve](THREE_CELL_D900_RECENTER_0920.md#clipped-left-reserves-for-the-full-first-rectangles)
is \(.000126126\) on the full first rectangle, regardless
of the second head. The [piecewise squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md#piecewise-curvature-on-892920)
then proves strictness throughout \([.892,.920]\) for every
profile in the region. The complementary positive second-head
region and other first-head regions still enter the global
optimality problem.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_negative_ray_complete_0920.py --full-price

The [common support packet](three_cell_d900_negative_ray_cap_bank_0920.json.xz)
stores the exact planes and the proposed nonnegative multipliers
for the adaptive contractions. It shares the complete head tree,
fixed price and checked angular polygon inputs with the local
replays. The directed work verifies the used Gaussian planes
once, even when they are used in many leaf proofs.
