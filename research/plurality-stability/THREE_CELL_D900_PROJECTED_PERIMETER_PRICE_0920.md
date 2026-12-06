# A projected-perimeter penalty for the .920 width-law price

Fix the .920 comparison, its sharp positive radial step row \(D_*\), the radial kernel \(K_0\) on ordinary-balanced profiles, and its two physical [radial probes](THREE_CELL_D900_JOINT_MOMENT_0920.md) \(\Phi\). Let \(z=p-(1,1,1)/3\) and let \(B=\Phi z\). The profile law may retain all the same angular moments as the [weighted angular variance price](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md). The argument below adds a single variance constraint across central radial panels.

## A sign-preserving price

On a fixed panel \(I_j\), write \(m_j=\nu(I_j)\), \(\bar z_j=m_j^{-1}\int_{I_j}z\,d\nu\), and choose \(\omega_j\) at most twice the minimum of \(R e^{-R^2/2}\) on \(I_j\). The [projected perimeter bound](THREE_CELL_WIDTH_LAW_PERIMETER_BUDGET.md) gives
\[
 \mathcal V(z)=
 \sum_j\omega_j\left(\frac1{m_j}\int_{I_j}|z|^2\,d\nu-|\bar z_j|^2\right)
 \le P_0,\qquad P_0=1.44,                                      \tag{WP1}
\]
for the width law of every actual balanced maximizer at any \(r\le.920\). To prove the improved ceiling, put probability weights \((3/2)W_n(A)\) on \(n\ge1\) and let \(X=r^n\) under this law. Since \(S_r(A)\ge S_r(T)\),
\[
 \mathbb E X\ge a_r:=\tfrac32(S_r(T)-1/3),\qquad
 r\log(1/r) S'_r(A)=\tfrac23\mathbb E[-X\log X].
\]
The function \(-x\log x\) is concave and decreases above \(e^{-1}\). Thus when \(a_r\ge e^{-1}\), Jensen bounds the last expectation above by \(-a_r\log a_r\). Below .80 use the elementary Parseval bound (WL2) at .80. A directed scalar pass on .001 slabs from .80 to .92 uses monotonicity of \(S_r(T)\) for the lower bound on \(a_r\) and the decreasing denominator \(r\log(1/r)\) at the right endpoint. Its maximum perimeter ceiling is below \(1.439363\). This uniformity permits applying the .920 comparison to the profile of an actual maximizer at an earlier rate. A width-law relaxation must treat the variance in (WP1) as the conditional variance over the complete panel, including both radial variation and any extra within-radius mixture.

Set \(\rho(t)=\omega_j/m_j\) on retained panels and zero elsewhere. For \(\lambda\ge0\), add \(\lambda(P_0-\mathcal V)\) to the upper comparison. Its pointwise contribution is \(-\lambda\rho(t)|z|^2\). The remaining positive panel-mean square is
\(\lambda\sum_j\omega_j|\bar z_j|^2\); it cannot be dropped. Let
\[
 H=cD_*-K_0+\Phi^*\Theta\Phi,\quad
 L=\sum_j\frac{\omega_j}{m_j^2}\,1_{I_j}\otimes1_{I_j}.
\]
The remaining radial curvature is exactly \(H-\lambda L\). Since \(L\preceq M_\rho\), where \(M_\rho\) denotes multiplication by \(\rho\), it suffices to use the stronger and directly certifiable condition
\[
        cD_*-K_0+\Phi^*\Theta\Phi-\lambda M_\rho\succeq0 .
                                                                 \tag{WP2}
\]
All operators here are on the ordinary-balanced scalar radial space, with vector-valued profiles handled componentwise. The positive outside term is still \(B^{\mathsf T}\Theta B\); if \(\Theta\) changes to certify (WP2), use its new value in every outside-head price. The scaled diagonal in the price evaluation becomes \(cD_*-\lambda\rho\). The angular residual block is unchanged. This method retains the shared physical heads and does not require adding a panel-mean coordinate for each panel.

In the directed implementation the effective pointwise row \(D'=cD_*-\lambda\rho\) is bounded below on every original sharp step by subtracting the largest intersecting panel coefficient. The reciprocal-row Gram gives a geometric Laguerre tail \(\epsilon\). In the negative radial curvature one may use the template form
\[
     (1-\epsilon)D'-(K_0)_{\le64}+\Phi^*\Theta\Phi\succeq0,
\]
because it is larger than the checked version built from the lower effective step row. Meanwhile the subtracted local variance price still uses the original exact panel constants in the support integrals. Below the angular part, the pointwise radial support uses \(D'\) and the radial template linear term uses \(2(1-\epsilon)D'g\). At the template constant, this adds the exact correction
\(- (1-\epsilon)\lambda\sum_j\omega_j|g_j|^2\). The radial template is constant on the same panels. The central penalties vanish on both tails. They are nonpositive in the pointwise score, so the existing width guard remains conservative when the signed template terms are evaluated with the corrected row.

## Directed radial curvature and bounded numerical tests

Take \(c=.92\), \(\lambda=.0015\), and 53 of the existing 77 panels, namely those contained in the physical annulus \([.2,3]\). Round \(2\min_{I_j}R e^{-R^2/2}\) down on a fixed dyadic grid. Use the exact matrix
\[
 \Theta=
 \begin{pmatrix}
  .824211850443 & -.099784653836\\
  -.099784653836 & .136078962247
 \end{pmatrix}.
\]
The directed reciprocal-row calculation gives minimum relative effective row greater than \(.6694\), a Laguerre-tail coefficient at most \(.0003390559\), and minimum inverse-Gram pivot greater than \(.02724\). This verifies (WP2) over every ordinary-balanced measurable profile at .920. With the same head quadratic, increasing the multiplier to .002 fails this particular sufficient Gram test.

At the same nominal central physical head and four weighted sine means used by the earlier width-law test, matched saved warm-start runs with the same width mesh, polar quadrature and optimizer schedule gave sampled uppers about \(-.00873239\) without the new penalty and \(-.01270251\) with it. With the final rational head quadratic and a further warm refit, the sampled upper is \(-.01307171\). A frozen earlier price gains less than \(1.8\cdot10^{-7}\) before refitting, so simply adding the local quadratic to a bank of existing prices is not effective. These comparison numbers are numerical support calculations, separate from the directed radial-curvature assertion. A complete central region would additionally require a full cover of the coupled physical and angular heads with directed local supports.

## Replay

From the canonical repository root:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_width_variance_price_0920.py

The checker only uses the two canonical .920 probe directions, the sharp row, the rational variance-law panel edges and the original rational .920 radial quadratic from the fixed-price record. The support refits use the existing finite numerical profile engine. The refits used the weaker cap 1.789. Switching that cap to the proved 1.44 decreases any unchanged price by exactly \(.0015(1.789-1.44)=.0005235\). No unrestricted endpoint follows from the reported curvature and numerical refits alone.

## Enlarged central region for actual maximizer widths

Enlarge the two physical moment rectangles and the twelve intervals
for the weighted sine means of the
[directed width-law neighborhood](THREE_CELL_D900_ANGULAR_VARIANCE_0920.md#directed-support-and-interval-join)
by a factor of 96 about their centers. For every profile in this
joint region satisfying the projected perimeter budget (WP1), the
new directed price gives .920 deficit greater than \(.00316\).
The proof uses the same profile in every radial and angular term.

Every actual planar maximizer anywhere in \([.892,.920]\) satisfies
(WP1), so its widths can be tested at both endpoints. The enlarged
first physical moment box lies outside the established .892
exterior radius .0259. The right reserve pays the same-profile
chord charge .00294 even using only strictness on the left.
Consequently these enlarged regions are excluded for actual
maximizers throughout \([.892,.920]\). The signed penalty is used
only with its perimeter hypothesis.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_projected_perimeter_price_0920.py

[Enlarged region checker](check_three_cell_d900_projected_perimeter_price_0920.py)
· [Repriced data](three_cell_d900_projected_perimeter_price_0920.json)

## Exact nonuniform schedule for all balanced widths

For an ordinary measurable width profile with value \(z(t)\) at
each \(t\), the stronger multiplication subtraction checked in
(WP2) gives an exact radial decomposition:
\[
 c\int D_*|z|^2\,d\nu-\langle z,H z\rangle
  =\int(cD_*-\lambda\rho)|z|^2\,d\nu
       -\langle z,(H-\lambda M_\rho)z\rangle .
                                                               \tag{WP3}
\]
The right side uses precisely the diagonal and template correction
of the enlarged-region replay. The positive outside two-probe
quadratic stays the same. In (WP3) the entire debit moves between
two terms of the same expression. Thus the price built from that
decomposition takes the additive constant zero and applies to
every balanced measurable width profile. The variances of a
local randomized width law do not cancel in this way.

The directed replay with zero additive constant gives the following
product regions, always centered at the previous width-law
neighborhood. A physical stretch applies to both radial rectangles,
and a sine stretch applies to all twelve interval coordinates.

| Physical stretch | Sine stretch | Deficit reserve at .920 |
| ---: | ---: | ---: |
| 143 | 143 | .0022 |
| 128 | 221 | .0022 |
| 96 | 378 | .0022 |
| 72 | 486 | .0022 |
| 144 | 144 | .002132 |

The left exterior bound is strict on all these boxes since
their physical first moment norms exceed .0259. In the
[squared-rate chord](THREE_CELL_SCALED_HERMITE_CHORD.md), curvature
\(9/5\) requires a .920 reserve above .002131389324288 using
only left strictness. All five boxes therefore give strict
comparison throughout \([.892,.920]\) for all balanced
measurable width profiles in their union.

## Full central physical rectangle with specified angular means

A separate price with the same certified radial schedule uses the
entire first box \([.172,.201]\times[.166,.196]\), with
\(0\le x_2\le.19559\) and \(y_2\le.255\).
The columns below give the lower bound on \(y_2\) and the stretch
of all twelve sine intervals about the recorded width-law centers.
The physical bounds remain the same for every row except for the
displayed lower bound.

| Lower bound on \(y_2\) | Sine stretch | Deficit reserve at .920 |
| ---: | ---: | ---: |
| .08 | 96 | .0022 |
| .08 | 102 | .002132 |
| .075 | 72 | .0022 |
| .071 | 48 | .0022 |
| .066 | 24 | .0022 |
| .062 | 1 | .0022 |

The directed support maximizes over the whole rectangle and
each corresponding sine box, then uses their exact convex
outside prices. The .892 exterior bound and the same squared-rate
curvature join every row continuously across \([.892,.920]\).
These conclusions use (WP3) and apply to all balanced measurable
widths in the stated regions.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_projected_perimeter_price_0920.py --case central

[Central physical-rectangle price](three_cell_d900_nonuniform_radial_schedule_central_0920.json)

A [joint feasibility example](THREE_CELL_D900_CENTRAL_PERIMETER_COMPATIBILITY_0920.md)
places an ordinary partition inside the central physical rectangle and
below the right-contact perimeter ceiling, with a first sine coordinate
outside the cited nominal-center angular boxes.
