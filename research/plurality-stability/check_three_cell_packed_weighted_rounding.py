#!/usr/bin/env python3
"""Replay the scalar guards for (PSR4) and (PSR5) using rationals."""

from fractions import Fraction
from math import factorial


def ten(power):
    return Fraction(10) ** power


def exponential_lower(x, terms):
    return sum(x**j / factorial(j) for j in range(terms))


def main():
    n = 1200
    e = ten(-n)
    k = ten(530) * (n + 1)**6
    sqrt_two_upper = Fraction(3, 2)
    translation_radius = Fraction(1, 16)

    # Inverse mass-map guard and lower perimeter bound (PSR5).
    factor = sqrt_two_upper * translation_radius * 4
    displacement = 4 * sqrt_two_upper / 200
    assert displacement + factor * translation_radius < translation_radius
    assert 4 * sqrt_two_upper / (1 - factor) < 10
    assert Fraction(4, 7) * 4 < 4  # squared half-Gaussian ray integral bound
    assert Fraction(8, 7) < 2      # first moment on that ray
    assert 10 * 4 < 200

    # Uniform weighted expectation at R = 4 sqrt(n+1).
    assert Fraction(65, 16) < exponential_lower(Fraction(7, 4), 4)
    assert Fraction(16, 65) + translation_radius < 1
    assert exponential_lower(Fraction(3), 4) > 10
    assert 625 * (n + 1) <= n**2
    assert (5 * (n + 1))**200 < ten(n)
    assert Fraction(n + 2, n + 1)**600 < 10
    assert Fraction(160, 3) * ten(-(n + 1)) < 1

    # One realization simultaneously satisfies all three Markov bounds.
    assert 200 * 5 < k
    assert 3 * Fraction(1, 4) < 1
    assert 20 * e < Fraction(1, 200)
    assert 8 * k < ten(538 + n // 100)
    assert 10 * 20 * 12 < ten(539) - ten(538)
    assert 20 + 32 * 200 * 12 < ten(5)

    # Quadratic perimeter stability and the new coarse entrance guard.
    assert ten(539 + 7) < (ten(280) - ten(5))**2
    assert 280 - Fraction(99, 200) * 3360 <= -1383
    print("PSR4–PSR5: weighted translated-clock entrance guards verified")


if __name__ == "__main__":
    main()
