"""Replay the exact two-link examples and the two fourth-log-difference tests."""

from fractions import Fraction
from math import comb, factorial

import sympy as sp


def stripped_coefficients(ell, terminal, order):
    """Use the beta-integral formula under the lower or upper tilt."""
    pole_products = [
        (ell + r) * (ell + order + r) for r in range(terminal + 1 - order)
    ]
    return [
        sp.prod(pole / (pole + k * (order - k)) for pole in pole_products)
        for k in range(order + 1)
    ]


def check_links(ell, terminal):
    n = terminal - 1
    lower = stripped_coefficients(ell, terminal, n)
    upper = stripped_coefficients(ell, terminal, terminal)
    for k in range(n + 1):
        a = (1 + k / (ell + 1)) * (1 - k / (ell + n))
        b = (1 + k / ell) * (1 - k / (ell + terminal))
        assert sp.cancel(upper[k] - a * lower[k]) == 0
        assert sp.cancel(upper[k + 1] - upper[1] * b * lower[k]) == 0


def check_terminal_three_ordinary_quotient():
    # The lower density is the ordinary one divided by C in transform space.
    # At the chosen algebraic rate, C(1)=3/2 and C(0)=C(2)=1.
    assert Fraction(48, 49)**20 < Fraction(2, 3)
    lower_moments = [Fraction(1), Fraction(1, 2), Fraction(1)]
    upper_moments = [Fraction(1), Fraction(2, 3), Fraction(2, 3), Fraction(1)]
    block_values = [Fraction(1), Fraction(3, 2), Fraction(1)]
    s = sp.Symbol("s")
    common = (1 + s / 3) * (1 - s / 5)
    a = common * (1 - s / 6)
    b = common * (1 + s / 4)
    for k in range(3):
        # Both Euler links acquire exactly the same common multiplier.
        lower = block_values[k] * lower_moments[k]
        assert a.subs(s, k) * lower == upper_moments[k]
        assert upper_moments[1] * b.subs(s, k) * lower == upper_moments[k + 1]

    z = sp.Symbol("z")
    lower = sum(comb(2, k) * m * z**k for k, m in enumerate(lower_moments))
    upper = sum(comb(3, k) * m * z**k for k, m in enumerate(upper_moments))
    assert lower == 1 + z + z**2
    assert upper == sp.expand((1 + z) * lower)
    assert sp.discriminant(lower, z) == -3


def check_terminal_four(ell):
    lower = stripped_coefficients(ell, 4, 3)
    upper = stripped_coefficients(ell, 4, 4)
    lower_x = 1 - 3 * lower[1]
    quartic_x_value = lower_x**2 + 4 * upper[1] * lower_x + 6 * upper[2] - 2
    expected = 24 * (ell**2 + 4 * ell - 2) / (
        (ell + 1) * (ell + 2)**4 * (ell + 3)
    )
    assert sp.cancel(quartic_x_value - expected) == 0
    modulus = ell**2 + 4 * ell - 2
    derivative_numerator = sp.cancel(2 * lower_x + 4 * upper[1] - sp.Rational(8, 5))
    assert sp.rem(derivative_numerator.as_numer_denom()[0], modulus, ell) == 0


def ordinary_moments(cumulants):
    moments = [Fraction(1)]
    for k in range(1, len(cumulants) + 1):
        moments.append(sum(
            comb(k - 1, j - 1) * cumulants[j - 1] * moments[k - j]
            for j in range(1, k + 1)
        ))
    return moments


def fourth_log_difference_ratio(moments, k):
    left, first, center, third, right = moments[k:k + 5]
    return left * center**6 * right / (first**4 * third**4)


def check_appell_controls():
    cumulants = [
        factorial(k - 1) * (
            Fraction(125, 9) * Fraction(1, 2)**k
            + Fraction(1, 3249) * Fraction(19, 2)**k
        )
        for k in range(1, 9)
    ]
    first = fourth_log_difference_ratio(ordinary_moments(cumulants), 4)
    assert first < Fraction(97, 100)

    p, q = Fraction(713, 47), Fraction(1580, 141)
    power_sums = [Fraction(19), Fraction(21)]
    for _ in range(2, 9):
        power_sums.append(p * power_sums[-1] - q * power_sums[-2])
    cumulants = [Fraction(1884, 79)] + [
        factorial(k - 1) * power_sums[k - 2] for k in range(2, 11)
    ]
    second = fourth_log_difference_ratio(ordinary_moments(cumulants), 6)
    assert second < Fraction(86, 100)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this checker without Python's optimization flag.")
    parameter = sp.Symbol("ell")
    for terminal in (4, 15):
        check_links(parameter, terminal)
    check_terminal_three_ordinary_quotient()
    check_terminal_four(parameter)
    check_appell_controls()
    print("Both links, the terminal-three and terminal-four collisions, and both PF tests passed.")
