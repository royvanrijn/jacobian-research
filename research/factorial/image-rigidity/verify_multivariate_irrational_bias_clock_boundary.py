#!/usr/bin/env python3
"""Replay the exact linked-positive independent Gaussian clock example."""

from fractions import Fraction
from math import comb


def ratio_weights(nodes, moments):
    """Apply the moment functional to each Lagrange basis polynomial."""
    weights = []
    for i, node in enumerate(nodes):
        numerator = [Fraction(1)]
        denominator = Fraction(1)
        for j, other in enumerate(nodes):
            if i == j:
                continue
            product = [Fraction(0)] * (len(numerator) + 1)
            for k, coefficient in enumerate(numerator):
                product[k] -= other * coefficient
                product[k + 1] += coefficient
            numerator = product
            denominator *= node - other
        weights.append(sum(c * m for c, m in zip(numerator, moments)) / denominator)
    return weights


def valuation(value, prime):
    numerator, denominator = value.as_integer_ratio()
    result = 0
    while numerator % prime == 0:
        numerator //= prime
        result += 1
    while denominator % prime == 0:
        denominator //= prime
        result -= 1
    return result


def normalized_parents(nodes, bases, masses, order):
    tilt = sum(w * u**order for w, u in zip(masses, bases))
    return [
        comb(order, k)
        * sum(w * u**order * t**k for w, u, t in zip(masses, bases, nodes))
        / tilt
        for k in range(order + 1)
    ]


def main():
    q = Fraction(19, 20)
    v = Fraction(20, 21)
    assert 0 < q < v < 1

    nodes = tuple(map(Fraction, ("1/16", "3/16", "1", "4")))
    lower_moments = [Fraction(1), q**-3 / 2, Fraction(1)]
    upper_moments = [
        Fraction(1),
        2 * q**-4 / (3 * v),
        2 * q**-4 / (3 * v**2),
        v**-3,
    ]
    last_weight = Fraction(1, 24)
    residual = [entry - last_weight * nodes[-1]**k for k, entry in enumerate(lower_moments)]
    alpha = ratio_weights(nodes[:-1], residual) + [last_weight]
    beta = ratio_weights(nodes, upper_moments)
    assert all(w > 0 for w in alpha + beta)
    assert sum(alpha) == sum(beta) == 1

    bases = [b / a for a, b in zip(alpha, beta)]
    raw_masses = [a / u**2 for a, u in zip(alpha, bases)]
    total = sum(raw_masses)
    masses = [w / total for w in raw_masses]
    assert all(w > 0 for w in masses)
    assert sum(masses) == 1

    lower, upper = [normalized_parents(nodes, bases, masses, j) for j in (2, 3)]
    assert lower == [1, q**-3, 1]
    assert upper == [1, 2 * q**-4 / v, 2 * q**-4 / v**2, v**-3]
    lower_ref = [entry * q ** (3 * k * (2 - k)) for k, entry in enumerate(lower)]
    upper_ref = [entry * q ** (2 * k * (3 - k)) * v**k for k, entry in enumerate(upper)]
    assert lower_ref == [1, 1, 1]
    assert upper_ref == [1, 2, 2, 1]
    assert upper_ref == [
        sum(lower_ref[i] for i in (k - 1, k) if 0 <= i < len(lower_ref))
        for k in range(4)
    ]
    assert lower_ref[1] ** 2 - 4 * lower_ref[0] * lower_ref[2] == -3
    assert sum(coefficient * (-1) ** k for k, coefficient in enumerate(lower_ref)) == 1

    # Along x=q_new/q the lower middle coefficient is x^3.
    # After removing 1+z the upper middle coefficient is 2x^4-1.
    lower_derivative = 3 * lower_ref[1]
    upper_derivative = 4 * upper_ref[1]
    assert upper_derivative - lower_derivative == 5

    a, b = [valuation(x, 19) for x in (q, v)]
    c, d = [valuation(x, 7) for x in (q, v)]
    assert a * d - b * c == -1
    print("Exact terminal-three independent clocks, shared quadratic, and linked atom weights passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the arithmetic checks.")
    main()
