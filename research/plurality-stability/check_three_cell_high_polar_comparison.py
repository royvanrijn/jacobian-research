"""Directed comparison of polar partitions through correlation .95."""

from argparse import ArgumentParser
from unittest.mock import patch

from flint import arb, ctx
import numpy as np

import check_three_cell_polar_interface_comparison as narrow
import check_three_cell_wide_polar_comparison as wide
from check_three_cell_polar_interface_comparison import (
    exact_float_vector_norm, probe_boxes, scalar_float_upper,
)

ctx.prec = 100
RATE_LO = arb(91) / 100
RATE_HI = arb(95) / 100
BASE_SQUARED = RATE_LO * RATE_LO
YOUNG = 4
TAIL = 140
CHART = wide.Chart(20, arb(53) / 100, arb(997) / 1000, arb(26) / 10000)
BANDS = ((9100, 9300), (9300, 9450), (9450, 9500))


def exterior_edges(chart):
    """Fixed rational panel endpoints in standardized radius."""
    parts = [(chart.center_milli, 8000, 10), (8000, 18000, 24),
             (18000, 35000, 78), (35000, 60000, 110),
             (60000, 110000, 60), (110000, 1000 * TAIL, 45)]
    edges = [parts[0][0]]
    for lo, hi, step in parts:
        edges.extend(range(lo+step, hi, step))
        edges.append(hi)
    return [arb(edge)/1000 for edge in edges]


def check_scalars(chart):
    pi = arb.pi()
    assert chart.spread < pi / 3
    assert (RATE_HI / RATE_LO) * (chart.spread - arb(1) / 2) + chart.spread**2 / 2 < arb(7) / 10
    assert chart.spread**2 * RATE_LO / 2 < (arb(57) / 100)**2
    x = arb(TAIL)
    assert RATE_LO * x + 1 <= x
    assert (-RATE_LO * x * (RATE_LO * x - 1) * arb(3) / 10).exp() < arb(1) / 100
    assert RATE_LO * (2 * pi).sqrt() * (1 / arb(2).sqrt()).erf() > arb(3) / 2
    assert (arb(3) / 2) * x * (arb(99) / 100) * (arb(9) / 32) / (1 + arb('.57') * x) > arb(1) / 2
    c = arb('.0027')
    assert (1 - BASE_SQUARED)**2 / (2 * (1 + BASE_SQUARED)) > c
    assert (1 + BASE_SQUARED) / 2 > arb('.9')
    assert (pi / arb('.9')).sqrt() < 2
    assert 1 / arb('.9') < 2
    tail_int = (1 + 1 / x)**2 * (x / (2 * c) + 1 / (4 * c * c * x)) * (-c * x * x).exp()
    assert 2 * (arb(3) / 4)**2 * 12500 * 4 * tail_int < arb(1) / 10**12
    assert (1+BASE_SQUARED)/2 - RATE_HI**2 > arb('.0115')
    assert 2 / (1 - RATE_HI**2) < 21
    assert RATE_HI * chart.center < arb('.05')
    assert 2 * RATE_HI * chart.center / x < arb('.01')
    for const, power in [('.38', '.0115'), ('21', '.9'), ('84', '.89')]:
        k = arb(power)
        assert arb(const) * (-k * x * x).exp() / (2 * k) < arb(1) / 10**60


def exact_mass_residual(blocks, low, high):
    lo, hi, sq, hi_sq, dv, v, dbar, _, _ = blocks
    rr = high * high
    total = arb(0)
    for Q, Delta, panel, row in zip(sq, dv, v, dbar):
        whole = ((2*rr-1)*Delta).expm1()/(2*rr-1)
        projection = ((rr-1)*Delta).expm1()/(rr-1)
        bracket = whole - projection*projection/panel
        assert bracket > 0
        total += (1-low*low)/row * ((rr-(1+BASE_SQUARED)/2)*Q).exp() * bracket
    return total.sqrt().upper()


def check_matrix(chart, matrix, error):
    """Bound the residual of a proposed binary64 factorization."""
    n = matrix.shape[0]
    assert np.max(np.abs(matrix)) < 10
    assert np.array_equal(matrix, matrix.T)
    rounding = arb(100 * n**3) / 2**52
    level = float(chart.finite_level.mid()) - .0001 - 1.01 * scalar_float_upper(error + rounding)
    head = np.eye(n) * level - matrix
    fac = np.linalg.cholesky(head)

    assert np.max(np.abs(fac)) < 3
    residual = float(np.max(np.abs(head - fac @ fac.T)))
    verified = arb(level) + n * arb(residual) + rounding + error
    assert verified < chart.finite_level
    return scalar_float_upper(verified)


def compare(chart, blocks, low, high):
    with patch.object(narrow, 'BASE_SQUARED', BASE_SQUARED):
        (a, ea), (b, eb), _, _ = probe_boxes(blocks, low, high)
    tmax = exact_mass_residual(blocks, low, high)
    h2 = wide.mixed_probe_square(chart, blocks, low, high)
    assert h2 < chart.probe_square - arb(1) / 10000
    KA, KB = blocks[-2:]
    A, B = exact_float_vector_norm(a), exact_float_vector_norm(b)
    assert A < 2 and B < 8, (A, B)
    assert np.max(np.abs(a)) < 1 and np.max(np.abs(b)) < 1
    dmin, dmax = 1 - high * high, 1 - low * low
    slope = (3 * low / (2 * (2 * arb.pi()).sqrt()) - high * high * chart.center)
    assert slope > 0
    regret = slope * arb.pi() / (2 * arb(3).sqrt() * dmax * chart.center)
    in_error = 2 * ((high + high * high) * chart.center**2).expm1() / dmin
    credit = regret - in_error - YOUNG - arb(1) / 100
    max_coeff = (3 / dmin - (arb(3) / 2) * credit) / 4
    coeff = scalar_float_upper(max_coeff)
    assert -100 < coeff < 0

    gamma = arb(-coeff)
    beta = arb(3) / 4
    eta = arb(1) / 20
    positive_coefficient = (beta*beta/gamma).upper()
    damp = (1-eta).lower()
    e1 = gamma*(1/eta-1)*(ea+beta/gamma*eb)**2
    e1 += positive_coefficient*eb*(2*B+eb)
    e2 = 2*(1/eta-1)*ea**2
    # Complete the negative square before relaxing the uncertain probe.
    # The only dependence on t after dropping the last negative diagonal is affine.
    worst = 0.
    for t in (0., scalar_float_upper(tmax)):
        assert 0 <= t < .08
        aa = np.r_[a, t]
        bb = np.r_[b, 0.]
        mixed = aa + float((beta/gamma).mid())*bb
        centered = np.pad(KA + .5 * KB, ((0, 1), (0, 1)))
        centered -= float((gamma*damp).mid())*np.outer(mixed, mixed)
        centered += float(positive_coefficient.mid())*np.outer(bb, bb)
        centered[-1, -1] = 0.
        common = np.pad(KA - KB, ((0, 1), (0, 1)))
        common -= float((2*damp).mid())*np.outer(aa, aa)
        common[-1, -1] = 0.
        eps = arb(1) / 10**8
        worst = max(worst, check_matrix(chart, centered, e1 + eps), check_matrix(chart, common, e2 + eps))

    return worst, h2


def verify_band(start, end):
    global RATE_LO, RATE_HI, BASE_SQUARED
    RATE_LO = arb(start) / 10000
    RATE_HI = arb(end) / 10000
    BASE_SQUARED = RATE_LO * RATE_LO
    check_scalars(CHART)
    with patch.multiple(wide, RATE_LO=RATE_LO, RATE_HI=RATE_HI,
                        BASE_SQUARED=BASE_SQUARED, exterior_edges=exterior_edges):
        blocks = wide.build_blocks(CHART)

        def cover(lo, hi):
            try:
                bound, _ = compare(CHART, blocks, arb(lo)/10000, arb(hi)/10000)
            except np.linalg.LinAlgError:
                if hi-lo == 1:
                    raise
                mid = (lo+hi)//2
                left_bound, left_count = cover(lo, mid)
                right_bound, right_count = cover(mid, hi)
                return max(left_bound, right_bound), left_count+right_count
            return bound, 1

        worst = 0.
        leaves = 0
        for lo in range(start, end, 2):
            bound, count = cover(lo, min(lo+2, end))
            leaves += count
            worst = max(worst, bound)
        print(f"Band [{start}/10000,{end}/10000], {leaves} checks, "
              f"finite upper {worst:.12f}", flush=True)

    combined = CHART.finite_level + arb(2)/10**6 + (arb(3)/YOUNG)*CHART.probe_square
    assert combined < arb(999)/1000


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--band", type=int, choices=range(3))
    args = parser.parse_args()
    bands = BANDS if args.band is None else (BANDS[args.band],)
    for start, end in bands:
        verify_band(start, end)


if __name__ == "__main__":
    main()
