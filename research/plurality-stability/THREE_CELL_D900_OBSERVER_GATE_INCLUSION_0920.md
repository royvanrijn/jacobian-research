# Complete observer superlevels on the low positive .920 ray

Use the sixteen D900 head coordinates \(h\) at \(.920\), with the
the inherited ray supports and \(x_2\ge0\), \(y_2\le.14\),
\(y_2-5x_2/9\ge-.230\). Write \(v\cdot h-U\) for the existing verified lower
affine plane for the first shared residual observer. The following
comparisons hold throughout \([.892,.920]\).

| First physical head | Sufficient head projection | Directed .920 gain upper |
| --- | ---: | ---: |
| \([.208,.229]\times[.106,.125]\) | \(v\cdot h-U\ge.0052\) | \(-.00033880\) |
| \([.227,.229]\times[.124,.125]\) | \(v\cdot h-U\ge.0038\) | \(-.00010916\) |

The affine projection is the sole extra condition.

## Conditioning by the head gate

A proof that \(v\cdot h-U\ge a\) can be applied as the ordinary
affine constraint \(-v\cdot h\le-U-a\) in the joint Gaussian
width support. On the full first rectangle, the checker bounds
each of the fourteen remaining head coordinates in both directions
at the reference level \(a_0=.0124\). The support uses the same
balanced three-label width profile throughout.

Let \(B_i^+(a_0)\), \(B_i^-(a_0)\) be those upper bounds on
\(h_i,-h_i\), and \(\lambda_i^+,\lambda_i^-\) their nonnegative
multipliers on the observer constraint. Reusing the same rational
dual query at \(a\le a_0\) replaces the two uppers by
\[
  B_i^\pm(a)=B_i^\pm(a_0)+\lambda_i^\pm(a_0-a).
\]
The dual support direction and Gaussian integral are unchanged.
The changed right-hand side gives the displayed correction
exactly.

Translate these intervals by the price center. The largest of the
four corner evaluations bounds the positive two-coordinate radial
quadratic. Sum the diagonal angular coefficients times the larger
squared endpoint in each coordinate. This yields a complete
directed squared tail bound on the gate, including profiles with
discontinuous or vanishing widths.

The lower observer plane and the verified squared observer norm
upper \(q_+\) give charge
\[
    \frac{(a-m_j^+)_{+}^2}{q_+},
\]
where \(m_j^+\) is the corresponding price's directed upper
template projection. The original upper-right ellipsoid formula,
with the new tail bound, minus this charge gives the strict
endpoint upper. The uniform left anchor and the same-profile
squared-rate chord apply throughout the interval.

## A balanced witness in the added projection range

Let \(h_*\) be the head of the exact rational reference width law
for the original upper-right prices. Mixing 199 parts of this law
with one part of the ordinary uniform-width simplex gives head
\((199/200)h_*\). Each ring remains balanced in expectation and
ordinary Gaussian balance remains exact. Its directed head is
strictly inside the original first rectangles and radial constraints,
and its observer-plane projection lies above both new thresholds
and below the previous \(.0124\) threshold.

This witness also yields ordinary width profiles with the same
strict inequalities. In each radial panel, partition increasingly
fine subpanels into pieces of the prescribed exact Gaussian masses
and assign the corresponding width atoms on those pieces. Their
ordinary balance is exact. The finite head integrals converge to
those of the displayed width law. Any sufficiently fine subdivision
therefore realizes the retained strict inequalities by a measurable
width profile. The witness shows that the added projection range is attained.

## Verification

Run the adjacent checker with the exact conditional-direction packet.
The default replay inherits the already checked observer plane, price
intercepts and observer norm bound. It checks all conditional
directions, both endpoint comparisons, the two chords and the exact
reference-law mixture. `--full-observer` and `--full-price` also
repeat the inherited verifications.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_observer_gate_inclusion_0920.py --full-observer --full-price
