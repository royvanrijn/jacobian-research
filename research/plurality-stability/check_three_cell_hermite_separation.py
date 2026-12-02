#!/usr/bin/env python3
"""Check the rational estimates in the three-cell Hermite separation proof."""

from fractions import Fraction as Q
from math import comb, factorial


def log_bounds(x, terms):
    y = (x - 1) / (x + 1)
    lower = 2 * sum(y ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    remainder = 2 * y ** (2 * terms + 1) / ((2 * terms + 1) * (1 - y * y))
    return lower, lower + remainder


def atan_bounds(x, terms):
    partial = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    next_partial = partial + (-1) ** terms * x ** (2 * terms + 1) / (2 * terms + 1)
    return min(partial, next_partial), max(partial, next_partial)


def arcsin_lower(x, terms):
    return sum(Q(comb(2 * j, j), 4**j * (2 * j + 1)) * x ** (2 * j + 1)
               for j in range(terms))


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def check_local_and_tail_constants(a, b, pi_lo, pi_hi):
    ell2_lower = Q(9, 8) / pi_hi
    require(ell2_lower > Q(1, 4) and Q(9, 8) / pi_lo < Q(5, 8) ** 2,
            "bounds on the centroid difference length")
    require(ell2_lower / (Q(5, 8) + 2) > Q(1, 8), "lower score margin")
    require(Q(3, 4) * (1 - b) * (3 * a - 1) / (3 * a) > Q(1, 10),
            "relative interface gap")
    require(a * (1 - b**2) > Q(1, 4), "normalized Mehler bound")
    alpha = Q(7, 32)
    require((alpha - b / (2 * (1 + b))) * 11**2 > 1, "spatial exponent reserve")
    require(11 * (1 + b) / (1 - b**2) ** 2 < 128, "Mehler gradient bound")
    require(2 * b / (1 - b**2) < 4, "score Hessian bound")
    h = Q(1, 2**44)
    require(Q(9, 5) / (1 - 4 * h) + Q(5, 64) + Q(1, 2**23) < Q(19, 10),
            "local quadratic interaction bound")

    sigma = Q(31, 32)
    require(24 * 79 / (Q(1, 8) * sigma * (1 - sigma**2)) < 2**18
            and b / sigma < Q(3, 4) and 2**18 * Q(3, 4)**64 < Q(1, 100),
            "degree-64 relative tail")
    require(1 - b > Q(1, 4) and b**2 > Q(1, 2)
            and (12 * pi_hi)**2 * 751 < 2**22 and ell2_lower > Q(1, 3),
            "additive truncation obstruction through degree 1500")


def main():
    a_lo, a_hi = log_bounds(Q(3, 2), 16)
    b_lo, b_hi = log_bounds(Q(3), 16)
    m1 = ((1 - 2 * a_hi) / 3, (1 - 2 * a_lo) / 3)
    m2 = ((1 + 2 * a_lo - b_hi) / 3, (1 + 2 * a_hi - b_lo) / 3)
    m3 = ((1 + b_lo) / 3, (1 + b_hi) / 3)

    u_lo, u_hi = atan_bounds(Q(1, 5), 10)
    v_lo, v_hi = atan_bounds(Q(1, 239), 10)
    pi_lo, pi_hi = Q(3141592, 10**6), Q(3141593, 10**6)
    require(pi_lo < 16 * u_lo - 4 * v_hi < 16 * u_hi - 4 * v_lo < pi_hi,
            "Machin enclosure")
    require(0 < m1[0] <= m1[1] < Q(1, 2), "first tilted mass enclosure")
    require(0 < m2[0] <= m2[1] < Q(1, 2), "second tilted mass enclosure")
    require(Q(1, 2) < m3[0] <= m3[1] < 1, "third tilted mass enclosure")

    radial = sum(max((lo - Q(1, 3)) ** 2, (hi - Q(1, 3)) ** 2)
                 for lo, hi in (m1, m2, m3))
    angular = Q(0)
    for mass in (m1[1], m2[1], 1 - m3[0]):
        x = pi_hi * mass
        require(0 < x < pi_lo / 2, "increasing sine interval")
        sine_upper = sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1)
                         for j in range(5))
        angular += (sine_upper / pi_lo) ** 2
    w2_cap = Q(167, 500)
    require(radial + angular < w2_cap, "joint degree-two cap")

    a, b = Q(69, 100), Q(18, 25)
    check_local_and_tail_constants(a, b, pi_lo, pi_hi)
    w1_cap = Q(3, 50)
    competitor_upper = (Q(1, 3) + Q(2, 3) * b**3 + (b - b**3) * w1_cap
                        + (b**2 - b**3) * w2_cap)
    r, s = arcsin_lower(b, 12), arcsin_lower(b / 2, 12)
    # Both arcsin(b) +/- arcsin(b/2) have positive termwise series.
    simplex_lower = Q(1, 3) + 3 * (r + s) / (4 * pi_hi) + 3 * (r + s) * (r - s) / (4 * pi_hi**2)
    require(simplex_lower - competitor_upper > Q(1, 2500), "strict deficit at upper endpoint")

    require(a > Q(1, 3) and b**2 < Q(3, 4), "correlation and arcsine range")
    require(1 - b**2 > Q(2, 3) ** 2 and 1 - b**2 / 4 > Q(9, 10) ** 2,
            "simplex derivative denominators")
    competitor_slope_lower = 2 * a**2 + (1 - 3 * b**2) * w1_cap + (2 * b - 3 * b**2) * w2_cap
    require(competitor_slope_lower > Q(55, 72), "strictly decreasing deficit lower bound")
    print("Local radius, relative tail, and additive obstruction rational estimates passed")
    print("W2 < 167/500 for balanced planar three-cell assignments")
    print("S_rho(T) - S_rho(A) > 1/2500 on [69/100, 18/25] if W1(A) <= 3/50")


if __name__ == "__main__":
    main()
