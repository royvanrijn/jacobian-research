"""Directed angular comparison with an arbitrary central assignment."""
from dataclasses import dataclass

from flint import arb, ctx
import numpy as np

from check_three_cell_polar_interface_comparison import (
    checked_center, continuous_lower_factor, exact_float_vector_norm,
    irange, probe_boxes, scalar_float_upper,
)

ctx.prec = 100
RATE_LO = arb(9) / 10
RATE_HI = arb(91) / 100
BASE_SQUARED = RATE_LO * RATE_LO
YOUNG = 4
TAIL = 70


@dataclass(frozen=True)
class Chart:
    center_milli: int
    spread: arb
    finite_level: arb
    probe_square: arb

    @property
    def center(self):
        return arb(self.center_milli) / 1000


CHARTS = (
    Chart(50, arb(13) / 20, arb(991) / 1000, arb(82) / 10000),
    Chart(30, arb(39) / 50, arb(1991) / 2000, arb(31) / 10000),
)


def exterior_edges(chart):
    """Exact panel endpoints in standardized radius."""
    parts = [(chart.center_milli, 8000, 12), (8000, 18000, 28),
             (18000, 35000, 81), (35000, 1000 * TAIL, 123)]
    edges = [parts[0][0]]
    for lo, hi, step in parts:
        edges.extend(range(lo + step, hi, step))
        edges.append(hi)
    return [arb(edge) / 1000 for edge in edges]


def angular_bounds(chart, x, X, y, Y):
    """Lower same-ray and upper cross-ray factors, divided by exp(k)."""
    k = RATE_LO * x * y
    u = chart.spread * k
    v = chart.spread * RATE_HI * X * Y
    length = 1 - 1 / (2 * chart.spread)
    # Integrate the affine cosine upper bound on the negative and positive parts.
    negative = (1 + u * length - (1 + u) * (-k / 2).exp()) / (u * u)
    z = v * length
    positive = (z.expm1() - z) / (v * v)
    upper = (-k).exp() * (negative + positive)
    lower = continuous_lower_factor(k * chart.spread * chart.spread / 2)
    assert lower > upper
    return lower, upper


def build_blocks(chart):
    edge = exterior_edges(chart)
    lo, hi = edge[:-1], edge[1:]
    sq = [x * x for x in lo]
    hi_sq = [x * x for x in hi]
    dv = [(z - x) / 2 for x, z in zip(sq, hi_sq)]
    v = [-(-x).expm1() for x in dv]
    vs = [x.sqrt() for x in v]
    pre = [-(1 + BASE_SQUARED) * z / 4 for z in sq]
    n = len(lo)
    sa = np.zeros((n, n))
    sb = np.zeros((n, n))
    dbar = [arb(0) for _ in range(n)]
    # The first central panel is discarded after proving its contribution nonnegative.
    central = [chart.center * j / 12 for j in range(1, 13)]
    for i, x in enumerate(lo):
        for j in range(i, n):
            y = lo[j]
            lower, upper = angular_bounds(chart, x, hi[i], y, hi[j])
            k = RATE_LO * x * y
            factor = vs[i] * vs[j] * (pre[i] + pre[j] + k).exp()
            sa[i, j] = checked_center(factor * lower)
            sb[i, j] = checked_center(factor * upper)
            diff = lower - upper
            f = y - RATE_LO * x
            dbar[i] += v[j] * (-f * f / 2).exp() * diff
            if j != i:
                f = x - RATE_LO * y
                dbar[j] += v[i] * (-f * f / 2).exp() * diff
        for y, Y in zip(central[:-1], central[1:]):
            lower, upper = angular_bounds(chart, x, hi[i], y, Y)
            f = y - RATE_LO * x
            panel_mass = -((y * y - Y * Y) / 2).expm1()
            dbar[i] += panel_mass * (-f * f / 2).exp() * (lower - upper)
        if i % 200 == 0:
            print("kernel rows", i, "/", n, flush=True)

    for x, X, halfsquare, row in zip(lo, hi, dv, dbar):
        assert x > 2 * X / 5
        assert row * (-BASE_SQUARED * halfsquare).exp() > min(x, arb(1)) / 2500
    factors = np.array([checked_center(1 / row.sqrt()) for row in dbar])
    assert np.min(factors) > .1 and np.max(factors) < 50000

    def normalize(kernel):
        upper = (factors[:, None] * kernel) * factors[None, :]
        assert np.min(upper) >= 0 and np.max(upper) < 3
        return upper + np.triu(upper, 1).T

    return lo, hi, sq, hi_sq, dv, v, dbar, normalize(sa), normalize(sb)


def mixed_probe_square(chart, blocks, low, high):
    _, hi, sq, _, _, v, dbar, _, _ = blocks
    r = irange(low, high)
    d = 1 - r * r
    total = arb(0)
    for endpoint, x2, panel, row in zip(hi, sq, v, dbar):
        bound = (r * chart.center * endpoint).expm1() + (r * chart.center)**2 / 2
        b2 = panel * (-(1 + BASE_SQUARED) * x2 / 2).exp() / (d * row)
        total += b2 * bound * bound
    return total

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
    c = arb('.0099')
    assert (1 - BASE_SQUARED)**2 / (2 * (1 + BASE_SQUARED)) > c
    assert (1 + BASE_SQUARED) / 2 > arb('.9')
    assert (pi / arb('.9')).sqrt() < 2
    assert 1 / arb('.9') < 2
    tail_int = (1 + 1 / x)**2 * (x / (2 * c) + 1 / (4 * c * c * x)) * (-c * x * x).exp()
    assert 2 * (arb(3) / 4)**2 * 12500 * 4 * tail_int < arb(1) / 10**12
    assert arb('.905') - RATE_HI**2 > arb('.076')
    assert 2 / (1 - RATE_HI**2) < 12
    assert RATE_HI * chart.center < arb('.05')
    assert 2 * RATE_HI * chart.center / x < arb('.01')
    for const, power in [('.38', '.076'), ('12', '.9'), ('48', '.89')]:
        k = arb(power)
        assert arb(const) * (-k * x * x).exp() / (2 * k) < arb(1) / 10**60


def check_matrix(chart, matrix, error):
    """Bound the residual of a proposed binary64 factorization."""
    n = matrix.shape[0]
    assert np.max(np.abs(matrix)) < 10
    assert np.array_equal(matrix, matrix.T)
    level = float(chart.finite_level.mid()) - .0001 - 1.01 * scalar_float_upper(error)
    head = np.eye(n) * level - matrix
    fac = np.linalg.cholesky(head)
    assert np.max(np.abs(fac)) < 3
    residual = float(np.max(np.abs(head - fac @ fac.T)))
    rounding = arb(100 * n**3) / 2**52
    verified = arb(level) + n * arb(residual) + rounding + error
    assert verified < chart.finite_level
    return scalar_float_upper(verified)


def compare(chart, blocks, low, high):
    (a, ea), (b, eb), tmax, _ = probe_boxes(blocks, low, high)
    h2 = mixed_probe_square(chart, blocks, low, high)
    assert h2 < chart.probe_square - arb(1) / 10000
    KA, KB = blocks[-2:]
    A, B = exact_float_vector_norm(a), exact_float_vector_norm(b)
    assert A < 1 and B < 3
    dmin, dmax = 1 - high * high, 1 - low * low
    slope = (3 * low / (2 * (2 * arb.pi()).sqrt()) - high * high * chart.center)
    assert slope > 0
    regret = slope * arb.pi() / (2 * arb(3).sqrt() * dmax * chart.center)
    in_error = 2 * ((high + high * high) * chart.center**2).expm1() / dmin
    credit = regret - in_error - YOUNG - arb(1) / 100
    max_coeff = (3 / dmin - (arb(3) / 2) * credit) / 4
    coeff = scalar_float_upper(max_coeff)
    assert -45 < coeff < 0

    worst = 0.
    for t in (0., scalar_float_upper(tmax)):
        assert 0 <= t < .04
        aa = np.r_[a, t]
        bb = np.r_[b, 0.]
        centered = np.pad(KA + .5 * KB, ((0, 1), (0, 1)))
        centered += coeff * np.outer(aa, aa)
        centered -= .75 * (np.outer(aa, bb) + np.outer(bb, aa))
        centered[-1, -1] = 0.
        common = np.pad(KA - KB, ((0, 1), (0, 1)))
        common -= 2 * np.outer(aa, aa)
        common[-1, -1] = 0.
        anorm = (A * A + arb(t) * arb(t)).sqrt()
        e1 = arb(abs(coeff)) * ea * (2 * anorm + ea)
        e1 += (arb(3) / 2) * (ea * (B + eb) + eb * anorm)
        e2 = 2 * ea * (2 * anorm + ea)
        eps = arb(1) / 10**9
        worst = max(worst, check_matrix(chart, centered, e1 + eps), check_matrix(chart, common, e2 + eps))
    return worst, h2


def verify_chart(chart):
    check_scalars(chart)
    print("standardized central radius", chart.center, "angular spread", chart.spread, flush=True)
    blocks = build_blocks(chart)
    worst = 0.
    for i in range(9000, 9100):
        rate_lo, rate_hi = arb(i) / 10000, arb(i + 1) / 10000
        bound, h2 = compare(chart, blocks, rate_lo, rate_hi)
        if i % 10 == 0 or i == 9099:
            print("slab", i, "finite bound", bound, "mixed probe square", h2, flush=True)
        worst = max(worst, bound)
    assert chart.finite_level + arb(2) / 10**6 + (arb(3) / YOUNG) * chart.probe_square < arb(998) / 1000
    print("full angular comparison < .998, finite norm", worst)


def main():
    for chart in CHARTS:
        verify_chart(chart)


if __name__ == "__main__":
    main()
