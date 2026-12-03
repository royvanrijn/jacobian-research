#!/usr/bin/env python3
"""Check scalar slack in UR1–UR6 using rational arithmetic."""

from fractions import Fraction


def main():
    pi_lower, pi_upper = Fraction(314, 100), Fraction(22, 7)
    field_bound = 10**10
    hole_radius = Fraction(1, 1000)
    repair_radius = Fraction(1, 10**17)
    nominal_limit = Fraction(1, 10**30)
    max_noise = Fraction(1, 10**8)
    # e^(-49/2) < (2.7)^(-24), arcsin(t) <= t+t^3.
    outer_tail = Fraction(10, 27)**24
    q_sigma = Fraction(1, 100)
    angle_sum = q_sigma + q_sigma**3 + 2 * max_noise
    disagreement = 3 * angle_sum / (2 * pi_lower)
    assert disagreement < Fraction("0.0049")
    assert Fraction(10, 7) * disagreement < Fraction("0.007")
    volume_error = Fraction("0.007") + 5 * outer_tail
    volume_error += (1 + 4 / hole_radius) * 2 * hole_radius**2
    assert volume_error < Fraction("0.016")
    assert Fraction(1, 3) - 2 * volume_error > Fraction(1, 4)
    assert 8 * Fraction(10, 7) * repair_radius**2 / 2 < nominal_limit
    assert 4 * (10**4 * field_bound**2) * nominal_limit < Fraction(1, 2)
    assert 8 * max_noise * 4 / hole_radius**2 < 1
    assert 10**6 * field_bound * 4 * 8 * Fraction(10, 7) < 10**19

    # Active tile count, gluing and cut flattening.
    assert 648 * (2 * (12 + 384) + 60 + 80 + 64) < 10**6
    assert 40 * Fraction(1, 1000) < Fraction(1, 2)
    assert 16 + 16 * pi_upper < 67

    # UR6. The tail exponent advantage is increasing for p >= 1.
    assert Fraction((40 - 1)**2, 8) >= 10 + 81
    assert Fraction(40 * 20 - 20, 8) > 10
    assert 2 * 10**20 * 256**2 < 10**26
    assert (7 * 10**19 + 67 * 81) * 2053**2 * 16 < 10**29
    # Relative to 10^(-4p-21), using p >= 1.
    weight_error = Fraction(21, 100)
    mass_error = Fraction(68, 10**7)
    assert weight_error + mass_error + Fraction(1, 100) < 1

    check_coarse_example(24, 110, 280, 940, 53, 8)
    check_coarse_example(80, 1020, 2100, 7350, 507, 119)
    print("UR1–UR6 scalar slacks pass for both stated coarse mismatch bounds.")


def check_coarse_example(radius, fit_exponent, mesh_exponent, noise_exponent,
                         mass_root_exponent, target_exponent):
    # UR5 evaluated for the stated target.
    kernel_bound = 2053
    assert fit_exponent % 2 == 0
    fit_error = Fraction(1, 10**fit_exponent)
    fit_error_root = Fraction(1, 10**(fit_exponent // 2))
    mesh = Fraction(1, 10**mesh_exponent)
    noise = Fraction(1, 10**noise_exponent)
    assert (2 * radius / mesh).denominator == 1
    assert mesh * (radius + 1) <= Fraction(1, 100)
    ell = 16 * mesh
    budget = (fit_error / 256)**2 / (2 * 10**20)
    assert (7 * 10**19 + 67 * (1 + 2 * radius)) * kernel_bound**2 * ell <= budget
    assert (noise / ell)**2 <= budget**5 / 10**44
    assert kernel_bound * ell * (1 + 2 * radius) <= Fraction(1, 10**17)
    assert kernel_bound * ell <= Fraction(1, 10**22)
    smoothing_length = fit_error_root * mesh
    assert noise <= smoothing_length
    assert 100 * (radius + 1) * smoothing_length <= 1

    tail = Fraction(10, 27)**((radius - 1)**2 // 2)
    mass_error = 4 * radius**2 * fit_error + tail
    mass_error_root_upper = Fraction(1, 10**mass_root_exponent)
    assert mass_error <= mass_error_root_upper**2
    smoothing_error = 100 * (radius + 1) * smoothing_length
    smoothing_error += 6000 * noise**2 / smoothing_length**3
    assert smoothing_error < 1
    perimeter_error = smoothing_error + 10**6 * (radius + 1) * fit_error_root
    perimeter_error += 10 * radius * tail + 34 * mass_error_root_upper
    target = Fraction(1, 10**target_exponent)
    assert 2 * mass_error < target
    assert 10**11 * perimeter_error < (2 * (target - 2 * mass_error))**4


if __name__ == "__main__":
    main()
