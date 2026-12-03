#!/usr/bin/env python3
"""Directed relative residual bounds for the compact Mehler subspace."""

from fractions import Fraction
from math import factorial

from flint import arb, ctx


def verify(upper, depth, hermite_degree, tangent_degree, normal_degree, rank_cap, *, split=False):
    b = arb(upper.numerator) / upper.denominator
    h = arb(depth.numerator) / depth.denominator
    phi_zero = (2 * arb.pi()).rsqrt()
    lower = arb(9) / 10

    # Uniform reflected pair-score floor U >= margin min(t/h, 1).
    margin = (2 * lower * h / (2 * (1 - lower**2)).sqrt()).erf() / 4
    assert margin > 0

    # Normal expansion parameter and trace of its missed coefficients.
    variance = 1 - b**2
    normal_parameter = b * h**2 / variance
    geometric_ratio = normal_parameter / (normal_degree + 2)
    assert 0 < geometric_ratio < 1
    normal_tail = (
        normal_parameter**(normal_degree + 1)
        / (factorial(normal_degree + 1) * (1 - geometric_ratio) * variance.sqrt())
    )
    normal_diagonal = (b * h**2 / (1 + b)).exp() / variance.sqrt()

    # Gaussian integration in the tangent coordinate gives a geometric
    # tail, including the full tangent trace multiplying normal_tail.
    shallow_trace = (
        b**(tangent_degree + 1) * normal_diagonal + normal_tail
    ) / (1 - b)
    shallow_loss = 24 * phi_zero * h / margin * shallow_trace
    deep_loss = 2 * b**(hermite_degree + 1) / margin
    if split:
        charge = 10000 * shallow_loss + 10 * deep_loss
        assert charge < 1
    else:
        charge = shallow_loss + deep_loss
        assert charge < arb(1) / 10000

    ordinary = (hermite_degree + 1) * (hermite_degree + 2) // 2
    strip_features = 3 * (tangent_degree + 1) * (normal_degree + 1)
    count = ordinary + strip_features
    assert count < rank_cap
    print(
        f"Band through {upper}, {count} scalar features, "
        f"split={split}, directed charge {charge.upper()}"
    )


def main():
    ctx.prec = 256
    verify(Fraction(91, 100), Fraction(3, 25), 133, 185, 4, 12000)
    verify(Fraction(19, 20), Fraction(3, 20), 240, 358, 6, 37000)
    verify(Fraction(91, 100), Fraction(3, 25), 60, 180, 4, 4700, split=True)
    verify(Fraction(19, 20), Fraction(3, 25), 110, 355, 5, 13000, split=True)


if __name__ == "__main__":
    main()
