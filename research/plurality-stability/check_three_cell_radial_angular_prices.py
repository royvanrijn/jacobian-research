"""Replay the directed Laguerre compression in (RP1)--(RP2)."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, arb_mat, arb_poly, ctx

from check_three_cell_radial_support_pressure import RATIO_ROWS, enclose, moments


DEGREE = 16
RATE = Fraction(4, 5)
FIRST = (
    11636932, 8363138, 5960361, 4296202, 3139111, 2319773, 1728782, 1296349,
    976780, 739007, 561195, 427646, 326923, 250645, 192649, 148388,
)
SECOND = (
    12065289, -8716279, -5434085, -3798190, -2706335, -1956860, -1439211, -1076115,
    -815251, -623044, -478509, -368391, -283943, -219039, -169152, -130825,
)


DIRECTION_835 = (
    10608996, 8319195, 6350839, 4848882, 3729715, 2892728, 2259548, 1774841,
    1400203, 1108584, 880427, 701223, 560001, 448363, 359836, 289415,
    233225, 188261, 152182, 123166, 99784, 80911, 65658, 53318,
)
DIRECTION_850 = (
    10167372, 8212792, 6447638, 5046223, 3969328, 3144064, 2506712, 2009372,
    1617575, 1306582, 1058343, 859381, 699414, 570460, 466251, 381835,
    313283, 257477, 211935, 174684, 144149, 119071, 98441, 81445,
)


def laguerre_gram(degree=DEGREE, rate=RATE, row_scale=Fraction(1)):
    """Gram matrix of the upper-rate probes centered in dnu/d_*(row_scale*t)."""
    intervals = [(Fraction(0), Fraction(19, 100) / row_scale,
                  enclose(Fraction(6, 25)) * enclose(row_scale).sqrt(), True)]
    intervals.extend(
        (left / row_scale, None if right is None else right / row_scale, enclose(cap), False)
        for left, right, cap in RATIO_ROWS
    )
    powers = [arb(0) for _ in range(4 * degree + 1)]
    for left, right, lower, near_origin in intervals:
        endpoints = (enclose(left).sqrt(), None if right is None else enclose(right).sqrt())
        integrals = moments(arb(1), *endpoints, 4 * degree + 1)
        for k in range(len(powers)):
            powers[k] += integrals[k + int(not near_origin)] / lower

    polynomials = [
        tuple(
            (2 * k, enclose(rate)**j * arb((-1)**k * comb(j, k)) / factorial(k))
            for k in range(j + 1)
        )
        for j in range(1, degree + 1)
    ]
    means = [sum(a * powers[k] for k, a in p) / powers[0] for p in polynomials]
    return arb_mat([
        [
            sum(a * b * powers[k + l] for k, a in p for l, b in q) - u * v * powers[0]
            for q, v in zip(polynomials, means)
        ]
        for p, u in zip(polynomials, means)
    ])


def positive_pivots(matrix):
    """Directed symmetric elimination on the lower triangular entries."""
    work = arb_mat(matrix)
    size = matrix.nrows()
    least_pivot = arb(100)
    for i in range(size):
        pivot = work[i, i]
        assert pivot > 0, (i, pivot)
        least_pivot = min(least_pivot, pivot.lower())
        for j in range(i + 1, size):
            for k in range(j, size):
                work[k, j] -= work[k, i] * work[j, i] / pivot
    return least_pivot


def verify(gram, probes, finite, total, rate=RATE, probe_rate=RATE):
    degree = gram.nrows()
    precision_matrix = arb_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    for tau, direction in probes:
        assert len(direction) <= degree
        v = [enclose(Fraction(x, 2**24) * (probe_rate / rate)**j)
             for j, x in enumerate(direction, 1)]
        vec = arb_mat([[x] for x in v + [arb(0)] * (degree - len(direction))])
        precision_matrix -= enclose(tau) * vec * vec.transpose()
    first_pivot = positive_pivots(precision_matrix)
    second_pivot = positive_pivots(enclose(finite) * precision_matrix.inv() - gram)
    cap = Fraction(25, 6)
    assert all(
        (cap * lower)**2 >= right if right is not None and right < 1 else cap * lower >= 1
        for _, right, lower in RATIO_ROWS
    )
    tail = rate**(2 * degree + 2) * (1 + 1 / (1 - rate**2)) * cap
    assert finite + tail < total < 1
    print(
        f"rank={len(probes)} finite={finite} total<{total} "
        f"min pivots={first_pivot}, {second_pivot}",
        flush=True,
    )


def polynomial_value(coefficients, point):
    value = arb(0)
    for coefficient in reversed(coefficients):
        value = value * point + coefficient
    return value


def positive_integral(coefficients, threshold):
    """Bound the positive part of the polynomial minus threshold on [0,40]."""
    score = coefficients[:]
    score[0] -= enclose(threshold)
    # The derivative of -exp(-t) times this primitive is exp(-t)*score.
    primitive = [
        sum(score[j] * (factorial(j) // factorial(i))
            for j in range(i, len(score)))
        for i in range(len(score))
    ]
    polynomial = arb_poly(score)
    cells = [(Fraction(0), Fraction(40), 0)]
    upper = arb(0)
    while cells:
        left, right, depth = cells.pop()
        x, y = enclose(left), enclose(right)
        midpoint = (left + right) / 2
        radius = enclose((right - left) / 2)
        shifted = polynomial(arb_poly([enclose(midpoint), 1]))
        values = shifted((-radius).union(radius))
        if values <= 0:
            continue
        if values >= 0:
            upper += (polynomial_value(primitive, x) * (-x).exp()
                      - polynomial_value(primitive, y) * (-y).exp())
        elif depth == 24:
            upper += max(arb(0), values.upper()) * ((-x).exp() - (-y).exp())
        else:
            cells.extend(((left, midpoint, depth + 1), (midpoint, right, depth + 1)))
    return upper


def verify_quantile_caps(
    direction=FIRST, rate=RATE, upper_price=Fraction(343,1000), lower_price=Fraction(448,1000),
    upper_cap=Fraction(27147,100000), lower_cap=Fraction(24846,100000),
):
    rate = enclose(rate)
    directions = [enclose(Fraction(x, 2**24)) for x in direction]
    coefficients = [arb(0) for _ in range(len(direction) + 1)]
    for j, direction in enumerate(directions, 1):
        for k in range(j + 1):
            coefficients[k] += direction * rate**j * ((-1)**k * comb(j, k)) / factorial(k)
    # The Laguerre bound |L_j(t)| <= exp(t/2) controls the entire tail.
    tail = 2 * (-arb(20)).exp() * sum(
        abs(direction) * rate**j for j, direction in enumerate(directions, 1)
    )
    for sign, threshold, upper in [(1, upper_price, upper_cap), (-1, lower_price, lower_cap)]:
        bound = (enclose(threshold / 3) + tail
                 + enclose(threshold) * (-arb(40)).exp()
                 + positive_integral([sign*c for c in coefficients], threshold))
        assert bound < enclose(upper)
        print("tercile endpoint upper",sign,bound.upper(),flush=True)


def verify_transported_rows():
    # The lower row is increasing, including its jump at 19/100.
    assert RATIO_ROWS[0][2]**2 >= Fraction(6, 25)**2 * Fraction(19, 100)
    assert all(a[2] <= b[2] for a, b in zip(RATIO_ROWS, RATIO_ROWS[1:]))
    cases = (
        ("4/5", "161/200", FIRST, "4/5", "715/1000", "778688/1000000", "779/1000"),
        ("161/200", "81/100", FIRST, "4/5", "751/1000", "796567/1000000", "797/1000"),
        ("81/100", "163/200", FIRST, "4/5", "793/1000", "814401/1000000", "815/1000"),
        ("163/200", "41/50", FIRST, "4/5", "842/1000", "832171/1000000", "833/1000"),
        ("41/50", "33/40", DIRECTION_835, "167/200", "167/250", "8381/10000", "4197/5000"),
        ("33/40", "83/100", DIRECTION_835, "167/200", "27/40", "4217/5000", "8451/10000"),
        ("83/100", "167/200", DIRECTION_835, "167/200", "681/1000", "8493/10000", "2129/2500"),
        ("167/200", "21/25", DIRECTION_850, "17/20", "167/250", "439/500", "8811/10000"),
        ("21/25", "169/200", DIRECTION_850, "17/20", "337/500", "4419/5000", "8881/10000"),
        ("169/200", "17/20", DIRECTION_850, "17/20", "341/500", "8891/10000", "8949/10000"),
        # These whole-group comparisons are used by the retained inner witnesses.
        ("41/50", "167/200", DIRECTION_835, "167/200", "681/1000", "863/1000", "433/500"),
        ("167/200", "17/20", DIRECTION_850, "17/20", "341/500", "903/1000", "909/1000"),
    )
    for lo, hi, direction, probe_rate, tau, finite, total in cases:
        lower, upper = Fraction(lo), Fraction(hi)
        row_scale = Fraction(9, 16) * lower**2 / (1 - lower**2)
        assert row_scale >= 1
        gram = laguerre_gram(24, upper, row_scale)
        print(f"transported row [{lo},{hi}]", flush=True)
        verify(gram, [(Fraction(tau), direction)], Fraction(finite), Fraction(total),
               upper, Fraction(probe_rate))
    verify_quantile_caps(DIRECTION_835, Fraction(167, 200),
                         Fraction(143, 500), Fraction(253, 500),
                         Fraction(1427, 5000), Fraction(2369, 10000))
    verify_quantile_caps(DIRECTION_850, Fraction(17, 20),
                         Fraction(251, 1000), Fraction(21, 40),
                         Fraction(581, 2000), Fraction(23, 100))


if __name__ == "__main__":
    ctx.prec = 192
    gram = laguerre_gram()
    verify(gram, [(Fraction(6781, 10000), FIRST)], Fraction(757, 1000), Fraction(153, 200))
    verify(
        gram,
        [(Fraction(503, 625), FIRST), (Fraction(3943, 10000), SECOND)],
        Fraction(459, 1000),
        Fraction(467, 1000),
    )
    verify_quantile_caps()
    verify_transported_rows()
