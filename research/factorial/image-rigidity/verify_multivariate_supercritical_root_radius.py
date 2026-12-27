"""Exact rational bounds for supercritical root autocorrelations (CPython 3.12)."""

from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O")


def exp_lower(x):
    return sum(x**i / factorial(i) for i in range(32))


def check(left, right, low, high):
    a = Q(left, 100)
    b = Q(right, 100)

    def density(t):
        value = (
            Q(98, 100)
            * (Q(49, 100) * t**2 - b * t)
            * exp_lower(a * (t**2 / 2 - t / 600) - t**3 / 6 - Q(15, 1000) * t**4)
        )
        assert value > 0
        return value

    lower = Q(0)
    for i in range(3, 9):
        x = Q(i, 4)
        first = min(density(x), density(x + Q(1, 4)))
        second = min(density(x), density(x + Q(96, 100)))
        lower += first * second
    lower *= Q(1, 4) - Q(1, 300)
    upper = Q(105, 100) ** 2 * b**2 / Q(196, 100)
    assert lower > Q(low, 1000) > Q(high, 1000) > upper
    print(a, b, "strict separation with bounds", Q(low, 1000), Q(high, 1000))


if __name__ == "__main__":
    check(0, 17, 59, 17)
    check(17, 28, 63, 45)
    check(28, 34, 67, 66)
