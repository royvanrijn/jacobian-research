#!/usr/bin/env python3
"""Exact scalar bounds for the conditional-centroid compact-core comparison."""

from fractions import Fraction
from math import factorial


def check_posterior_centroid_constant() -> None:
    exp_one_upper = sum(Fraction(1, factorial(n)) for n in range(7))
    exp_one_upper += Fraction(8, 7 * factorial(7))
    assert exp_one_upper < Fraction(11, 4)
    assert Fraction(11, 4)**5 < 6**3
    assert Fraction(2, 3) < Fraction(5, 6)**2
    integrated_hessian_upper = Fraction(6, 5) - Fraction(6, 25) * Fraction(5, 3)
    assert integrated_hessian_upper == Fraction(4, 5)
    penalty = Fraction(1, 6) - 3 * integrated_hessian_upper / 36
    assert penalty == Fraction(1, 10)
    assert Fraction(314, 100) > Fraction(25, 8)
    assert Fraction(1, 2 * Fraction(25, 8)) == Fraction(2, 5)**2

    pi_upper = Fraction(22, 7)
    assert Fraction(39, 100)**2 < 1 / (2 * pi_upper)
    a = Fraction(7, 10)
    assert Fraction(39, 100) * (a - a**3 / 6) > Fraction(1, 4)
    assert Fraction(72, 25) < 3
    assert 2 * pi_upper * Fraction(11, 4)**3 < 200


def check_core_degrees() -> None:
    entries = [
        (Fraction(91, 100), 36, Fraction(424, 427), 212),
        (Fraction(19, 20), 50, Fraction(806, 809), 403),
    ]
    for band_end, radius, trial_rate, degree in entries:
        assert band_end < trial_rate < 1
        numerator = 40 * radius * trial_rate / (degree + 1)
        numerator *= (band_end / trial_rate)**(degree + 1)
        assert (10000 * numerator)**2 < (1 - trial_rate)**3
        print(f"CP5: rate <= {band_end}, core {radius}, degree {degree}, relative tail < 1/10000.")


if __name__ == "__main__":
    check_posterior_centroid_constant()
    check_core_degrees()
