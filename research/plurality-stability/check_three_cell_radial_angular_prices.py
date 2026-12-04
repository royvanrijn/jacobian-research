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


def laguerre_gram():
    """Gram matrix of the upper-rate probes centered in dnu/d_*."""
    intervals = [(Fraction(0), Fraction(19, 100), Fraction(6, 25), True)]
    intervals.extend((left, right, cap, False) for left, right, cap in RATIO_ROWS)
    powers = [arb(0) for _ in range(4 * DEGREE + 1)]
    for left, right, lower, near_origin in intervals:
        endpoints = (enclose(left).sqrt(), None if right is None else enclose(right).sqrt())
        integrals = moments(arb(1), *endpoints, 4 * DEGREE + 1)
        for k in range(len(powers)):
            powers[k] += integrals[k + int(not near_origin)] / enclose(lower)

    polynomials = [
        tuple(
            (2 * k, enclose(RATE)**j * arb((-1)**k * comb(j, k)) / factorial(k))
            for k in range(j + 1)
        )
        for j in range(1, DEGREE + 1)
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


def verify(gram, probes, finite, total):
    precision_matrix = arb_mat([[int(i == j) for j in range(DEGREE)] for i in range(DEGREE)])
    for tau, direction in probes:
        vec = arb_mat([[enclose(Fraction(x, 2**24))] for x in direction])
        precision_matrix -= enclose(tau) * vec * vec.transpose()
    first_pivot = positive_pivots(precision_matrix)
    second_pivot = positive_pivots(enclose(finite) * precision_matrix.inv() - gram)
    cap = Fraction(25, 6)
    assert all(
        (cap * lower)**2 >= right if right is not None and right < 1 else cap * lower >= 1
        for _, right, lower in RATIO_ROWS
    )
    tail = RATE**(2 * DEGREE + 2) * (1 + 1 / (1 - RATE**2)) * cap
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


def verify_quantile_caps():
    rate = enclose(RATE)
    directions = [enclose(Fraction(x, 2**24)) for x in FIRST]
    coefficients = [arb(0) for _ in range(DEGREE + 1)]
    for j, direction in enumerate(directions, 1):
        for k in range(j + 1):
            coefficients[k] += direction * rate**j * ((-1)**k * comb(j, k)) / factorial(k)
    # The Laguerre bound |L_j(t)| <= exp(t/2) controls the entire tail.
    tail = 2 * (-arb(20)).exp() * sum(
        abs(direction) * rate**j for j, direction in enumerate(directions, 1)
    )
    for sign, threshold, upper in [(1, Fraction(343,1000), Fraction(27147,100000)),
                                   (-1, Fraction(448,1000), Fraction(24846,100000))]:
        bound = (enclose(threshold / 3) + tail
                 + enclose(threshold) * (-arb(40)).exp()
                 + positive_integral([sign*c for c in coefficients], threshold))
        assert bound < enclose(upper)
        print("tercile endpoint upper",sign,bound.upper(),flush=True)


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
