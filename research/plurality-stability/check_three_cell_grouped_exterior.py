"""Directed Borell and quota bounds for one-dimensional grouped exterior charts."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache

from flint import arb, ctx


def exact(value):
    return arb(value.numerator) / value.denominator


def value_simplex(r, pi):
    return arb(1) / 3 + 3 * ((-r).acos() ** 2 - (r / 2).acos() ** 2) / (4 * pi ** 2)


def compress(theta, sigma):
    return (sigma * theta.erfinv()).erf()


def borell_upper(p, observation, mean_sine, pi):
    if not (p > 0 and p < 1):
        return None
    square_quantile = 2 * (2 * p - 1).erfinv() ** 2
    if not square_quantile < 2:
        return None
    return p ** 2 + observation / (2 * pi) * (-square_quantile / (1 + mean_sine)).exp()


def diagonal_borell_upper(p, rate, pi):
    """Use increasing integrand and 256 exact right endpoints."""
    angle = rate.asin()
    square_quantile = 2 * (2 * p - 1).erfinv() ** 2
    count = 256
    return p ** 2 + angle / (2 * pi * count) * sum(
        (-square_quantile / (1 + (angle * j / count).sin())).exp()
        for j in range(1, count + 1)
    )


@lru_cache(maxsize=16384)
def slab(r_low, r_high):
    pi = arb.pi()
    l, u = exact(r_low), exact(r_high)
    span = l.union(u)
    simplex_lower = value_simplex(l, pi).lower()
    angle = span.asin()
    price_angle_upper = u.asin().upper()
    angle_average = (1 - (1 - span ** 2).sqrt()) / angle
    price_low = (arb(2) / 3 - (1 - simplex_lower - 2 * (1 - u) / 3) / 2).lower()
    price_high = (arb(7) / 6 + price_angle_upper / pi - simplex_lower - (1 - u) / 6).upper()
    quota = arb(7) / 8
    quota_gap = quota - arb(2) / 3
    interior_upper = (2 * diagonal_borell_upper(quota / 2, u, pi)
                      + diagonal_borell_upper(1 - quota, u, pi))
    from_interior = (arb(2) / 3
                     + (interior_upper - simplex_lower
                        - arb(3) / 2 * (1 - u) * quota_gap ** 2) / (3 * quota_gap))
    price_high = min(price_high, from_interior.upper())
    return span, simplex_lower, angle, angle_average, price_low, price_high


def rectangle(r_low, r_high, theta_low, theta_high, pi, target_margin):
    span, simplex_lower, angle, angle_average, price_low, price_high = slab(r_low, r_high)
    lower, upper = exact(theta_low), exact(theta_high)
    if upper < price_low or lower > price_high:
        return "price"
    theta = lower.union(upper)
    sigma = (1 - span ** 2).sqrt()
    p_low = compress(theta, sigma)
    p_high = 1 - compress(1 - theta, sigma)
    for p in (p_low, p_high):
        energy = borell_upper(p, angle, angle_average, pi)
        if energy is None:
            return None
        bound = 2 * theta - arb(1) / 3 + arb(3) / 2 * (energy - 2 * theta * p)
        if not bound < simplex_lower - target_margin:
            if theta_high - theta_low > Fraction(1, 200):
                return None
            improved = diagonal_borell_upper(p.upper(), exact(r_high), pi)
            sharper = 2 * theta - arb(1) / 3 + arb(3) / 2 * (improved - 2 * theta * p)
            if not sharper < simplex_lower - target_margin:
                return None
    return "energy"


def verify():
    ctx.prec = 100
    pi = arb.pi()
    target = arb(1) / 1000
    roots = [(Fraction(3, 4), Fraction(947, 1000), Fraction(0), Fraction(1), 0)]
    counts = Counter()
    while roots:
        lo, hi, a, b, depth = roots.pop()
        result = rectangle(lo, hi, a, b, pi, target)
        if result is not None:
            counts[result] += 1
            continue
        if depth >= 28:
            raise ValueError(f"Uncovered rectangle {lo}, {hi}, {a}, {b}")
        # The price and endpoint functions are somewhat steeper in theta.
        if hi - lo >= b - a:
            mid = (lo + hi) / 2
            roots.extend(((lo, mid, a, b, depth + 1), (mid, hi, a, b, depth + 1)))
        else:
            mid = (a + b) / 2
            roots.extend(((lo, hi, a, mid, depth + 1), (lo, hi, mid, b, depth + 1)))
    print("Borell gap > 1/1000 on [3/4,947/1000].", dict(counts))


def check_repeated_word_curvature():
    """Disprove global quantile convexity for a five-interval word."""
    rate = arb(4) / 5
    variance = 1 - rate ** 2
    boundaries = [arb(a) / 10 for a in (-13, -12, -11, 1)]
    word = (0, 1, 0, 2, 0)
    speeds = (-2, -2, 0, -1)

    def label_product(j, k):
        a, b = word[j:j + 2]
        c, d = word[k:k + 2]
        return int(a == c) + int(b == d) - int(a == d) - int(b == c)

    value = arb(0)
    for j, a in enumerate(boundaries):
        for k, b in enumerate(boundaries):
            gaussian = ((2 * rate * a * b - rate ** 2 * (a ** 2 + b ** 2))
                        / (2 * variance)).exp() / variance.sqrt()
            weight = speeds[j] * speeds[k]
            weight -= rate * speeds[j] ** 2 * ((a ** 2 - b ** 2) / 2).exp()
            value += label_product(j, k) * gaussian * weight
    assert value < -arb(4) / 25
    print("Repeated-strip half-Hessian direction:", value)


if __name__ == "__main__":
    verify()
    check_repeated_word_curvature()
