"""Finite checks for SEPARATING.md, using only exact integer and rational operations."""

from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt, prod


def log_bounds(x):
    """Sum the positive series for 2 atanh(t), bounding its tail geometrically."""
    if not 1 <= x <= 3:
        raise ValueError("outside the intended log interval")
    t = (x - 1) / (x + 1)
    lo = 2 * sum(t**k / k for k in range(1, 50, 2))
    return lo, lo + 2 * t**51 / (51 * (1 - t*t))


def exp_bounds(x):
    if not 0 <= x <= 4:
        raise ValueError("outside the intended exponential interval")
    lo = sum(x**j / factorial(j) for j in range(31))
    return lo, lo + x**31 / factorial(31) / (1 - x / 32)


def trial(u):
    if len(u) != 3 or min(u) <= 0 or sum(u) != 1:
        raise ValueError("expected three positive probabilities of total mass one")
    scale = 10**14
    lo = hi = F(0)
    for z, p in enumerate(u):
        # Directly enumerate the coalition and independently check the failure law.
        d = sum(prod(u[i] for i in draws)
                for draws in product(range(3), repeat=4) if z in draws)
        if d != 1 - (1-p)**4:
            raise ArithmeticError("wrong failure probability")
        a = isqrt(isqrt(scale**4 * d.denominator // d.numerator))
        assert a**4 * d <= scale**4 < (a+1)**4 * d
        lo += p * a / scale
        hi += p * (a+1) / scale
    lower, upper = log_bounds(F(3))
    return (F("0.05515468") * upper < log_bounds(lo)[0]
            and log_bounds(hi)[1] < F("0.05515469") * lower)


def ternary():
    assert trial([F(a, 625) for a in (82, 82, 461)])
    assert not trial([F(1, 3)]*3)
    # Six distinct points certify the polynomial identity of degree at most five.
    for i in range(6):
        x = F(i, 10)
        lhs = F(2, 3)**4 - 2*x*(1-x)**4 - (1-2*x)*(2*x)**4
        rhs = F(2, 81)*(3*x-1)**2*(135*x**3 + 54*x**2 - 33*x + 8)
        assert lhs == rhs
    assert 33**2 < 4*54*8
    assert log_bounds(F(81, 65))[1] < 4*F("0.050078")*log_bounds(F(3))[0]
    print("R_3(4,1) trial in (0.05515468, 0.05515469), iid optimum < 0.050078")


def ratios():
    a, b = exp_bounds(F(1))
    u, v = log_bounds(F(2))
    assert F("1.30600") < a*u*u < b*v*v < F("1.30601")
    c = F(7, 4)
    coeff = 2*c*c*(1/exp_bounds(c)[1] + 1/exp_bounds(2*c)[1])
    assert coeff > F("1.2493")
    assert coeff / (4 / a**2) > F("2.30")
    print("one-outsider ratio in (1.30600, 1.30601), ternary pair ratio > 2.30")


def witnesses():
    masses = (F(1, 6), F(2, 6), F(3, 6))
    # Masks label subsets of the three outcomes. Combine all 27 ordered draws.
    outcomes = {}
    for draws in product(range(3), repeat=3):
        mask = sum(1 << x for x in set(draws))
        outcomes[mask] = outcomes.get(mask, 0) + prod(masses[x] for x in draws)
    assert sum(outcomes.values()) == 1
    mass = [sum((p for x, p in enumerate(masses) if a & (1 << x)), F(0))
            for a in range(8)]
    count = 0
    for sets in product(range(8), repeat=3):
        hit = sum(p for mask, p in outcomes.items() if all(mask & a for a in sets))
        bound = prod(1-(1-mass[a])**(3-j) for j, a in enumerate(sets))
        assert hit >= bound
        if sets == (1, 2, 4):
            assert hit == 6*prod(masses)
            # Each individual hit probability cannot be used without the loss in (4).
            assert hit < prod(1-(1-mass[a])**3 for a in sets)
        count += 1
    assert count == 512
    print("512 ordered set triples passed, stronger product rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable all checks")
    ternary()
    ratios()
    witnesses()
