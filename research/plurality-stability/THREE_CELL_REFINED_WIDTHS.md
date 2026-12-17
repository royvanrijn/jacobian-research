# Refined width knots for three cells

Use the balanced circular width law and the notation of
[LR1–LR3](THREE_CELL_LOCAL_ROUNDING.md) and
[AR1–AR4](THREE_CELL_ADAPTIVE_ROUNDING.md). Thus \(z=p-(1,1,1)/3\),
\(d\nu=2ye^{-y^2}dy\), \(h=\min(1,y)\), \(E=\int h|z|^2d\nu\), and
\(X_r\) is the gain of the three independently centred arcs over
the tripod. AR4 ends at \(.9325\). Its
[ceiling for fixed pair prices](THREE_CELL_ADAPTIVE_ROUNDING.md#a-ceiling-for-every-rounding-choice-with-fixed-pair-prices)
shows that the rounding debit on a width grid of adjacent ratio
\(1.1\) consumes almost all of the available reserve. Here the
width grid is refined and the same proof is continued through
\(.9335\).

These are internal computer-assisted results. They have had no
independent review, independent replay or formal verification.

## RF1. Small energy on \([.9325,.933]\)

For \(.9325\le r\le.933\) and \(0<\sqrt E\le.00035\),
\[
                       X_r<-.001E .
\]
This is [LR2](THREE_CELL_LOCAL_ROUNDING.md#lr2-signed-projections-for-small-energy)
with the threshold \(.00035\) kept on a shorter step. LR2 proves the
knot inequality of [RW1](THREE_CELL_RECIPROCAL_WIDTHS.md#rw1-a-reciprocal-estimate-for-the-mean)
at \(.9325\) for this threshold with \(q=.005\). The same reciprocal
and matrix checks pass at \(.933\). The RW chord coefficient of this
step is below \(.000048\), which is smaller than the \(.0013\) used in
RW1, and every other allowance of RW1 holds on \([.92,.935]\). The
two loss coefficients of RW1 therefore exceed \(.001\) as before.

## RF2. Aligned comparison on \([.9325,.933]\)

For every balanced measurable width law with \(E>0\),
\[
                X_r<-.00005E\qquad(.9325\le r\le.933).
\]
RF1 covers \(\sqrt E\le.00035\). Assume \(\sqrt E>.00035\).

**Left end.** At \(.9325\) keep the certificate of
[AR4](THREE_CELL_ADAPTIVE_ROUNDING.md#ar4-extension-through-9325)
unchanged, with \(p_0=.0012\), \(b=.00036\) and the kernel budgets
\(.00015\widehat E_C+.00033\widehat Y_C\). It leaves \(.00003\) per
\(Y_C\).

**Right end.** At \(.933\) use the compact interval, the 172 radial
controls, the pair inequality (3) of
[GPW1](THREE_CELL_GRAM_PRICES.md) and the simplex test of
[AR1](THREE_CELL_ADAPTIVE_ROUNDING.md#ar1-a-convex-test-at-each-radial-control)
on the following width knots. On each side of zero take 255 magnitudes
in equal logarithmic steps between the GPW1 endpoints, rounded to
multiples of \(1/(3\cdot10^{12})\) as in GPW1. The replay checks that
adjacent magnitudes have ratio at most \(1.05\). The smallest
magnitude is \(4\cdot10^{-6}\) as before. The arguments of AR1, of
[LR1 (1)](THREE_CELL_LOCAL_ROUNDING.md#lr1-a-local-charge-for-every-rounding-interval)
and of GPW1 use the knots only through the stated inequalities, so
they apply to this grid. In particular the integer error bounds of
GPW1 do not involve the number of knots.

The rounding coefficient is \(c_r<4.6\). The replay verifies the
signwise caps
\[
            v_-=.002287,\qquad v_+=.002575
\]
in the stored form of AR1, the multiplier inequalities AR1 (4), and
with
\[
                   b=.00043,\qquad p_0=.0012
\]
the pair inequality after repair and the simplex test. The normalized
surplus before subtracting \(p_0\) exceeds \(.00167\). The intervals
incident to zero cost at most
\[
   4.6\cdot(2/3)(4\cdot10^{-6})^2\sqrt\pi/2<.00036E,
\]
since \(E>.00035^2\). The LR1 kernel interpolation at \(.933\) costs
at most \(.00016\widehat E_C+.00035\widehat Y_C\) by the same checker
function with these two budgets. This leaves \(.00008\) per \(Y_C\).

**The slab.** The RW chord coefficient is below \(.000048\), and
\[
        (\sqrt{.00003}+\sqrt{.00008})^2>4(.000048).
\]
By the square identity of
[RW2](THREE_CELL_RECIPROCAL_WIDTHS.md#rw2-two-gram-prices-with-asymmetric-curvature-costs)
the two reserves pay the compact chord error. Keep
\(18(.000048)E_J\) for the part outside \(C\). The balance leakage of
LR1 is unchanged because the stored multipliers have magnitude at
most 3. With RW truncation (1), valid on \([.92,.935]\),
\[
\begin{split}
 X_r\le{}&-(.97(.0012)-.00016-.00024-.00003)E_C-(.2-.17)E_-\\
 &-(.15-.11-.005-18(.000048))E_J-(.86-.11)E_F\\
 &+(.00036+.00031)E .
\end{split}
\]
At the left end the first coefficient is the larger number of AR4.
All four loss coefficients exceed \(.00036+.00031+.00005\). This
proves RF2.

## RF4. The slab \([.933,.9335]\)

For every balanced measurable width law with \(E>0\),
\[
                X_r<-.00005E\qquad(.933\le r\le.9335).
\]
The proof is that of RF1 and RF2 with these changes.

* **Small energy.** The reciprocal and matrix checks of LR2 pass at
  \(.9335\) with threshold \(.00032\) and \(q=.005\). So
  \(X_r<-.001E\) for \(\sqrt E\le.00032\) on the slab.
* **Both ends** use the refined grid, \(b=.00043\) and the budgets
  \(.00016\widehat E_C+.00035\widehat Y_C\), which the checker function
  verifies at both rates. Each end leaves \(.00008\) per \(Y_C\). The
  simplex test holds with \(p_0=.0013\) at both ends. The surplus is
  at least \(.00167\) at \(.933\) and \(.00242\) at \(.9335\). At
  \(.9335\) the caps are \(v_-=.002297\), \(v_+=.002586\) and
  \(c_r<4.62\).
* **The slab.** The chord coefficient is below \(.000049\) and
  \((2\sqrt{.00008})^2>4(.000049)\). The intervals at zero cost at most
  \(4.62\cdot(2/3)(4\cdot10^{-6})^2\sqrt\pi/2<.00043E\) since
  \(E>.00032^2\). The four loss coefficients of RF2, with \(.0013\),
  \(.000049\) in place of \(.0012\), \(.000048\), exceed
  \(.00043+.00031+.00005\).

## RF3. Unrestricted consequence

For every \(d\ge2\) and \(0<r\le1867/2000=.9335\), the regular simplex
cylinder uniquely maximizes Gaussian noise stability over all
ordinary measurable balanced three-cell partitions, up to orthogonal
maps, permutations and null sets.

Through \(.9325\) this is AR4. On \((.9325,.9335]\) repeat the argument
of [AR3](THREE_CELL_ADAPTIVE_ROUNDING.md#ar3-unrestricted-consequence):
[Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://doi.org/10.1017/fms.2021.56)
give existence and reduction of maximizers to the plane, labelwise
circular rearrangement bounds their gain by \(X_r\), RF2 and RF4 force
\(E=0\), and [GPW2](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions)
gives the equality case. The balanced low-influence voting bound
follows at each fixed rate by
[Isaksson–Mossel, Theorem 1.10](https://arxiv.org/abs/0903.3362).

## Why the refinement gives room

On the AR grid the caps are \(v_-=.00910\) and \(v_+=.01025\) at
\(.9325\). On the refined grid they are a quarter of that. With all
multipliers equal to one the radius debit at a knot falls from about
\(.006\) to \(.010\) down to \(.0027\) to \(.0030\), which is several
times the reserve \(p_0\). The stored prices of one rate do not serve
at another: [the transfer diagnostic](check_three_cell_adaptive_rounding_transfer.py)
gives reserve \(-.0144\) at \(.933\) for the \(.9325\) prices on the AR
grid. New prices are needed at each rate.

## Search

The [search script](search_three_cell_gram_prices.py) with its
[pair loop](search_three_cell_gram_prices.cpp) produced the stored
files. It is not part of the proof. It keeps every pair inequality
by a repair after each step, so that only the simplex test is
optimized, and runs Adam ascent on a soft minimum of the simplex
tests over the pair charges and the multipliers. The Gram vectors and
balance multipliers are those of the AR4 file at \(.9325\),
interpolated at the new knots.

| Stage | Start | Steps | Reserve in the floating model |
| --- | --- | ---: | ---: |
| AR grid, \(.933\) | AR4 prices of \(.9325\) | 900 | \(-.0017\) |
| Refined grid, multipliers one, \(b=.0004\) | previous stage, interpolated | 1000 | \(+.00028\) |
| Same | previous stage | 1500 | \(+.00126\) |
| Refined grid with multipliers, \(b=.0004\) | previous stage | 290 | \(+.00163\) |

The search used \(b=.0004\). The replay uses the larger \(b=.00043\) of
RF2 and two error units per charge, and gives \(.00167\). The floating
model counts three units.

The \(.9335\) files came from 2000 steps started at the \(.933\) files,
from \(-.034\) to \(+.0024\) in the floating model.

The AR grid alone did not reach a positive reserve at \(.933\) in
900 steps. Extrapolating the three stored AR files linearly or
quadratically in the rate fails outright, with reserve \(-.57\).

## Directed replay

Run `python3 check_three_cell_refined_widths.py` in this directory
with assertions enabled, NumPy, python-flint and g++ with OpenMP.
The [checker](check_three_cell_refined_widths.py) verifies the
allowances above, the RF1 reciprocal test at \(.933\) by the
[LR2 functions](check_three_cell_local_rounding.py), the caps, AR1 (4)
and the GPW1 pair and triple tests by
[check_knot](check_three_cell_gram_prices.py) with the
[integer pair loop](check_three_cell_gram_prices.cpp) compiled for 510
knots. The left end is replayed by the
[AR checker](check_three_cell_adaptive_rounding.py).

| Rate | Gram inputs in RW2 format, 510 columns | Multipliers | Largest repair in units of \(2^{-14}\) | Surplus lower bound |
| ---: | --- | --- | ---: | ---: |
| .933 | [Prices](three_cell_refined_widths_9330.xz) | [Charges](three_cell_refined_widths_9330_fees.xz) | 1 | .00167 |
| .9335 | [Prices](three_cell_refined_widths_9335.xz) | [Charges](three_cell_refined_widths_9335_fees.xz) | 1 | .00242 |

The multiplier file contains the \(172\times510\) integers
\(2^{18}u_{ik}\) in row order, signed little-endian 32-bit, compressed
with XZ.

## Open

* Slabs beyond \(.9335\). At \(.934\) the kernel budgets must rise to
  about \(.00017,.00037\), and the small-energy radius falls toward
  \(.00028\) at \(.935\), which raises the cost of the intervals at zero.
* Beyond \(.935\) the continuum estimates stop before the certificates do. Evaluating the
  existing checker functions at higher rates, with no proof, gives the following.

  | Rate | Largest radius \(\sqrt E\) passing the LR2 test with \(q=.005\) | Tilt test \(B(3.5)+.15<.871\) of RW truncation | RW chord coefficient for a step \(.0005\) |
  | ---: | ---: | --- | ---: |
  | .935 | .00028 | holds, .857 | .000051 |
  | .94 | .00017 | fails, .877 | .000062 |
  | .945 | .0001 | fails, .897 | .000077 |
  | .95 | none of the radii tried down to .00003 | fails, .918 | .000097 |
  | .96 | none | fails, .961 | .000168 |
  | .975 | none | fails, 1.028 | .000533 |

  So from about \(.94\) the compact interval must extend past \(3.5\) with new radial controls,
  the small-energy theorem needs a new form, and the smallest knot \(4\cdot10^{-6}\) must
  shrink because the cost of the intervals at zero is divided by the least energy. The step
  between certificates must also shrink.
* The centred value \(X_r\) is positive for some profiles from about
  \(.961\). This comparison cannot pass that rate. See
  [the ceiling](THREE_CELL_CENTRED_ARC_CEILING.md).
