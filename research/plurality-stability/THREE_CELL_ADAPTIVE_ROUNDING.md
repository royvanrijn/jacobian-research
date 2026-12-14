# Joint Gram and rounding prices for three cells

Use the balanced circular width law of
[LR1–LR3](THREE_CELL_LOCAL_ROUNDING.md). Thus \(p\) takes values
in the three-label simplex, \(z=p-(1,1,1)/3\) has mean zero under
\(d\nu=2y e^{-y^2}dy\), and \(E=\int h|z|^2d\nu\) with \(h=\min(1,y)\).
Write \(X_r\) for the gain of the three independently centered arcs
over the tripod. The positive equal-mass part of
[Heilman's Theorem 1.2](sources/heilman-2608.00333v1.pdf#page=3)
applies through \(2/5\). We continue the width comparison beyond
LR3 by allowing each radial control to choose how to pay for
rounding at adjacent knots.

## AR1. A convex test at each radial control

Keep the common pair prices, balance multipliers and Gram vectors
of [GPW1](THREE_CELL_GRAM_PRICES.md). Let \(B_i(x)\) be the unary
coefficient after the repaired pair charges, before any reserve
or rounding debit. Fix the nonzero scalar knots \(x_k\) of LR1,
and write \(c_r=\sqrt\pi r/\sqrt{1-r^2}\).
Choose numbers \(d_{ik}\ge0\) subject to
\[
        d_{ik}+d_{i,k+1}\ \ge\ |x_{k+1}-x_k|                      \tag{1}
\]
on consecutive knots **of the same sign**. For uniform reserves
\(p_0\) per unit energy and \(b\) per unit radius-weighted energy,
the simplex test is the nonnegativity of the sum of the three
linear interpolants of
\[
 S_i(x_k)=x_k^2\left[B_i(x_k)-p_0-b\,y_i/h_i\right]
                 -c_r(y_i/h_i)d_{ik}^2,\qquad S_i(0)=0 .          \tag{2}
\]
It suffices to check the vertices of each mesh box cut by the
zero-sum plane, as in GPW1.

To see why the radial choices are independent, fix a radius \(y\)
and a scalar change \(x\) on a nonzero interval. Its unbiased
rounding \(Z\) is the same at all indices. At **each** index,
LR1 (1) gives \(\mathbb E[d_i(Z)^2]\ge\operatorname{Var}(Z)\).
Multiply by \(P_i(y)y_i\) and sum. Reproduction of \(y\) by the
Bernstein tags pays the required \(y\operatorname{Var}(Z)\).
Intervals meeting zero are paid separately by LR1, and any extra
nonnegative charge there can be dropped. This proves sufficiency
with the same common product law, even on self-pairs.

For fixed pair prices this is a convex feasibility problem, with
linear adjacency constraints and concave quadratic superlevel
constraints. The following equivalent description gives a way to
diagnose the limiting states. At a fixed index let \(w^v\) be the
four GPW1 vertex weights, combined at repeated knots, normalized
by their sum and omitting zero weights. Let \(W\) be their convex
hull. Set \(a_k=B_i(x_k)-b y_i/h_i\) and \(g=c_r y_i/h_i\).
The best attainable \(p_0\) is
\[
 \min_{w\in W}\left\{w\cdot a
      -g\min_{d\text{ satisfying }(1)}
                \sum_k w_k d_k^2/x_k^2\right\}.                 \tag{3}
\]
Both minimizations use nonnegative weights or charges. Indeed
one can cap each \(d_k\) at the larger incident edge length without
hurting feasibility or the objective. For each such \(d\) take the
vector of normalized vertex surpluses before \(p_0\). Their
coordinatewise downward closure is convex by concavity and closed
by compactness. If the constant vector \(p_0\) lies outside it,
strict separation supplies nonnegative separating coefficients,
which can be normalized to a probability on vertices. Their
mixture gives a \(w\) for which the expression in braces is
strictly below \(p_0\). The reverse inequality follows by averaging
any feasible test. This proves (3) without assuming a convex class
of partitions or convexity in the Gram factors.

### Stored form

For each sign choose a cap \(v_\pm\) satisfying
\(c_r(x_{k+1}-x_k)^2\le v_\pm(|x_k|+|x_{k+1}|)^2\).
Use \(d_{ik}=\sqrt{v_\pm/c_r}\,|x_k|\,u_{ik}\).
The stored nonnegative dyadics \(u_{ik}\) satisfy the stronger
linear inequalities
\[
 |x_k|u_{ik}+|x_{k+1}|u_{i,k+1}\ge |x_k|+|x_{k+1}|.              \tag{4}
\]
Hence the GPW1 test uses a radius debit
\(q_{ik}=b+v_\pm u_{ik}^2\) at each knot. Equal multipliers recover
the signwise choice \(u_{ik}=1\). The search updated the multipliers
on violated triples together with the pair and Gram prices, then
projected adjacent multipliers onto (4). Only the stored numbers
and directed checks enter the proof.

## AR2. Aligned comparison through .932

For every balanced measurable width law with \(E>0\),
\[
                X_r<-.001E\qquad (.93\le r\le .931).
\]
Use [LR2](THREE_CELL_LOCAL_ROUNDING.md#lr2-signed-projections-for-small-energy)
when \(\sqrt E\le.00035\). Otherwise use the compact region
\(C=[10^{-6},3.5]\), energy decomposition and hats of
[RW2](THREE_CELL_RECIPROCAL_WIDTHS.md) and GPW1. On intervals
incident to zero the LR1 cost is bounded by
\[
  4.521\cdot(2/3)(4\cdot10^{-6})^2\sqrt\pi/2<.00035E .
\]
For the .931 certificate take
\[
 v_-=.00899,\quad v_+=.01013,\quad b=.00039,\quad p_0=.0026 .
\]
All inequalities (4) hold. After the GPW1 pair repair and the
debit \(q_{ik}y_i/h_i\), the minimum normalized surplus before
subtracting \(p_0\) exceeds .00269. Thus the summed test pays
\(.97p_0\widehat E_C+b\widehat Y_C\) in addition to the nonzero
rounding cost. Here the .97 is from Bernstein interpolation of
\(h\), while the tags reproduce \(y\) exactly.

At .931 the LR1 kernel interpolation costs at most
\(.00013\widehat E_C+.00030\widehat Y_C\), by the same Cauchy
circle estimate, panel bounds below 1 and convex interpolation
from 1 to 3.5. This leaves .00009 per \(Y_C\). At .93 retain
the original LR1 allowances and .00043 per \(Y_C\), reducing its
\(p_0=.003\) to .0026. The RW chord coefficient is bounded by
\[
 \frac{8.5(.001)^2}{8(.92)(1-.931^2)^{5/2}}<.00018,\qquad
 (\sqrt{.00043}+\sqrt{.00009})^2>4(.00018).
\]
Consequently the two reserves pay the compact chord error by
the RW2 square identity. Keep \(18(.00018)E_J\) for the part
outside \(C\). LR1 balance leakage is unchanged because the
multipliers still have magnitude at most 3. Combining with
RW truncation (1) gives
\[
\begin{split}
 X_r\le{}&
 -(.97(.0026)-.00013-.00024-.00003)E_C-(.2-.17)E_-\\
 &-(.15-.11-.005-18(.00018))E_J-(.86-.11)E_F\\
 &+(.00035+.00031)E .
\end{split}
\]
All four loss coefficients exceed \(.00035+.00031+.001\).

### Where the adaptive charges matter

At zero-based control 108, \(y_i=1.4\), take the pure triple
\((-1/3,-1/3,2/3)\). The normalized weights of the negative and
positive endpoints are \(1/3,2/3\). The stored multipliers there
are \(209667/2^{18}\) and \(186562/2^{18}\). Resetting **all**
multipliers to one with the same caps, \(b\) and repaired Gram
prices gives surplus below \(-.00347\) even before subtracting
\(p_0\). The downward-rounded residual differs from the exact
one by less than
\[
             3/2^{24}+2\cdot172\cdot64/2^{36}<10^{-6}.
\]
This covers two units on the unary term, one on the summed pair
charge and two per mass coefficient with repaired charges at
most 64. Thus redistribution improves this test by more than
.006. This comparison holds the other prices fixed. It gives
no obstruction to refitting them with signwise rounding.

### Transferring the excess reserve

On \([.931,.932]\) we obtain \(X_r<-.00005 E\) for all
\(E>0\). Again LR2 covers \(\sqrt E\le.00035\). For larger energy
use the same proof with a common \(p_0=.0012\). At .932 use
\[
           v_-=.00906,\qquad v_+=.01021,\qquad b=.00037 .
\]
The replay gives a normalized surplus exceeding .00158. The
kernel cost is at most \(.00015\widehat E_C+.00033\widehat Y_C\)
at this endpoint, leaving .00004 per \(Y_C\). At .931 use the
preceding kernel estimate. As \(\widehat Y_C\le3.5\widehat E_C\),
lowering \(p_0\) frees \((.0026-.0012)/3.5=.0004\) per \(Y_C\)
in the control test itself, since \(y_i/h_i\le3.5\). This raises
the left reserve to .00049. The chord coefficient is below
.00019 and
\[
       (\sqrt{.00049}+\sqrt{.00004})^2>4(.00019).
\]
Using \(c_r<4.577\) raises the zero-interval cost to at most
\(.00036E\). In the preceding gain inequality the compact loss
is now
\[
 .97(.0012)-.00015-.00024-.00003=.000744
        >.00036+.00031+.00005 .
\]
The other losses exceed the same sum with .00019 in the chord
term. This proves the claimed strict bound.

### A ceiling for every rounding choice with fixed pair prices

For any mixture \(w\) in (3) assign nonnegative weights
\(\lambda_e\) to adjacent edges \(e\) of the same sign. Put
\(D_e=|x_{k+1}-x_k|\) and \(L_k=\sum_{e\ni k}\lambda_e/D_e\).
Take \(L_k=0\) whenever \(w_k=0\). Then even the **exact** test
(1), with no signwise caps, satisfies
\[
  p_0\le w\cdot a-\sum_e\lambda_e
             +\sum_{k:w_k>0}\frac{x_k^2L_k^2}{4g w_k}.             \tag{5}
\]
Indeed \(\sum L_kd_k\ge\sum\lambda_e\) by (1). Complete the
square in \(L_kd_k-gw_kd_k^2/x_k^2\) after averaging the
normalized vertex tests. This uses all the width intervals
together. A single vertex with no adjacent knots in its support
would give no positive lower bound on the rounding cost.

Apply (5) at .932, \(b=.00037\), index 99, \(y_i=1.1\), with
the repaired prices held fixed. Number the nonzero knots from
zero in increasing order. In each row below fix deviations at
knots \(i,j\) and round the third to knots \(k,k+1\). Normalize
each vertex by its own sum of squared rounded deviations in expectation
before mixing.

| \(i\) | \(j\) | \(k\) | Mixture weight |
| ---: | ---: | ---: | ---: |
| 33 | 33 | 223 | .38777121 |
| 33 | 224 | 32 | .15122839 |
| 34 | 34 | 222 | .46100040 |

For edges starting at \(32,33,222,223\) take weights
\(10^{-8}(22469,641581,50471,1445337)\) respectively and zero
elsewhere. With the same \(10^{-6}\) upward allowance on \(B_i\),
(5) gives \(p_0<.001607\). The achieved global minimum exceeds
.001585. Thus less than .000022 remains available by changing
only the rounding charges. The six supporting deviations are near
\([-.01919,-.01605]\) and \([.02931,.03543]\). This identifies
specific intervals to refine and does not limit a new set of
Gram prices or give an obstruction for actual partitions.

## AR3. Unrestricted consequence

For every \(d\ge2\) and \(0<r\le233/250=.932\), the regular
simplex cylinder uniquely maximizes Gaussian noise stability over
all ordinary measurable balanced three-cell partitions, up to
orthogonal maps, permutations and null sets.

Use [LR3](THREE_CELL_LOCAL_ROUNDING.md#lr3-consequence-for-ordinary-partitions)
through .93. Above it,
[Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://doi.org/10.1017/fms.2021.56)
give existence and reduction of maximizers to the plane. By
labelwise circular rearrangement their gain is at most \(X_r\).
Thus AR2 forces \(E=0\). Equality then forces the fixed tiling by
three sectors by [GPW2](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions).
The balanced low-influence voting bound follows with arbitrary
additive error at each fixed rate by
[Isaksson–Mossel, Theorem 1.10](https://arxiv.org/abs/0903.3362).

## AR4. Extension through .9325

For positive energy on \([.932,.9325]\) the same argument gives \(X_r<-.00005E\).
LR2 still covers \(\sqrt E\le.00035\). At .9325 take
\[
           v_-=.00910,\qquad v_+=.01025,\qquad b=.00036 .
\]
The replay verifies (4) and the triple test with \(p_0=.0012\).
The same interpolation budgets .00015 and .00033 hold through
.9325 and \(c_r<4.577\). At .932 transfer another
\((.0015-.0012)/3.5>.00008\) from its verified surplus to the
radius reserve. This leaves .00012 and .00003 at the two ends.
The chord coefficient is below .000048 and
\[
       (\sqrt{.00012}+\sqrt{.00003})^2>4(.000048).
\]
Thus the preceding loss estimate holds unchanged.

Consequently the uniqueness and voting statements of AR3 hold
for all \(0<r\le373/400=.9325\), using the identical reduction,
rearrangement and equality argument on this additional slab.

## Directed replay

Run `python3 check_three_cell_adaptive_rounding.py` here with assertions enabled, NumPy, python-flint
and g++ with OpenMP. The [checker](check_three_cell_adaptive_rounding.py)
uses [LR1](check_three_cell_local_rounding.py),
[RW interpolation](check_three_cell_reciprocal_widths.py),
[GPW integer bounds and triples](check_three_cell_gram_prices.py),
[GPW pair repairs](check_three_cell_gram_prices.cpp) and
[BWP kernel tables](check_three_cell_bernstein_width_prices.py).
The left endpoint and small energies use the [LR replay](THREE_CELL_LOCAL_ROUNDING.md#directed-replay).

| Rate | Gram inputs in RW2 format | Multipliers | Largest repair in units of \(2^{-14}\) |
| ---: | --- | --- | ---: |
| .931 | [Prices](three_cell_adaptive_rounding_9310.xz) | [Charges](three_cell_adaptive_rounding_9310_fees.xz) | 6 |
| .932 | [Prices](three_cell_adaptive_rounding_9320.xz) | [Charges](three_cell_adaptive_rounding_9320_fees.xz) | 3 |
| .9325 | [Prices](three_cell_adaptive_rounding_9325.xz) | [Charges](three_cell_adaptive_rounding_9325_fees.xz) | 3 |

The last column precedes the two further error units from LR1.
Each charge file contains the \(172\times256\) integers \(2^{18}u_{ik}\)
in row order, signed little-endian 32-bit, compressed with XZ.
The exploratory optimization is unnecessary for verification.
These are internal computer-assisted results. Independent review
and formal verification remain separate.
