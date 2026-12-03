#!/usr/bin/env python3
"""Exact scalar checks for Gaussian-weighted pinning and the new launch."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_short_collar import check_binary_support, check_chart_noise, ten
from check_three_cell_near_one_short_physical_chart import check_physical_chart


def check_pinning():
    # WP1, including the linear positive-ray width term.
    assert 20 * 180000 + 4 * 32400 + 42 * 11880 + 640 < 5_000_000
    assert 12 * 400 * 4 < 20000
    assert 5 * ten(4) * 5 * ten(6) * ten(-13) < Fraction(1, 4)
    assert 32 * 8 == 16**2
    assert 32 * 4 * Fraction(22, 7) < 21**2


def check_price_and_pivot(e):
    assert 280 - Fraction(99, 200) * 2540 < -977
    mismatch = ten(-977)
    pivot_bound = ten(-481)
    assert 16 * e < pivot_bound
    assert mismatch * 320 / (9 * ten(-13)) < pivot_bound**2

    # CF4, including the widened Gaussian far tail.
    square_root_mismatch = ten(-488)
    assert square_root_mismatch**2 >= mismatch
    lam = square_root_mismatch + e
    cutoff = 4000
    score_bound = 400 * (1 + cutoff**2)
    derivative_bound = 12000 + 402 + 3000 * cutoff**2
    variation_error = 4 * derivative_bound * square_root_mismatch * lam
    variation_error += 1100 * score_bound * lam + 819200 * ten(-666666)
    assert variation_error / 2 < 2 * ten(-475)
    assert Fraction(3, 2) * ten(5) * 2 * ten(-475) < ten(-469)
    return pivot_bound, ten(-469) * e


def check_shell():
    e = ten(-2540)
    slope = ten(-12)
    alpha = slope * ten(-8)
    fine_fit = ten(-14) * alpha**2
    radius = ten(1174)
    h = ten(-626)
    first_cut = ten(4)
    seed_slope = ten(-20) * slope
    seed_scale = max(first_cut, ten(220))
    support = ten(150) * (100 * (4 * seed_scale + 1))**4 / (2 * seed_slope)**4
    assert support < ten(1168)
    assert radius >= max(ten(90) / fine_fit**5, ten(6) * support)
    assert ten(16) * support * e < 1
    assert 2 * e * radius <= ten(-55) * fine_fit**2
    assert e * radius**2 <= ten(-35) * slope
    assert 4 * e * (8 * radius + 1) < ten(-14)
    force_error = 720 * seed_slope * first_cut**2 + ten(5) * e * radius
    force_error += 2 * ten(27) / radius**3
    force_error += ten(-190) + 20 * e * first_cut**2 + 4 * first_cut * e
    force_error += 50 * first_cut * factorial(100) / (first_cut**2 / 16)**100
    assert force_error < ten(-8) * slope

    pivot, beta = check_price_and_pivot(e)
    eps = e * (pivot + e * radius) + beta
    assert beta < e and e * radius < ten(-20)
    assert pivot < Fraction(1, 4)

    # WP4--WP5. All tails use the same q as GS2.
    q = ten(-166666)
    energy = 200 * slope**2 / radius + slope * (e * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-1181)
    assert root_bound**2 > local_energy
    budget = root_bound + radius * local_energy + eps * radius**2 + radius**4 * q
    assert slope + budget < ten(-10)
    assert ten(12) * budget < h

    # Actual centered weight about the fitted apex.
    support_radius = 3 * radius
    apex = pivot + e * radius / 8
    nu = 2 * e * apex
    eta = e**2
    assert apex < Fraction(1, 2)
    assert nu * support_radius + eta * support_radius**2 < Fraction(1, 4)
    assert (nu + eta * support_radius) * support_radius**2 < ten(-13)
    assert 2 * radius * e < ten(-17)
    assert 5 * ten(4) * 5 * ten(6) * ten(-13) < Fraction(1, 4)

    # Smaller chart size from SP2.
    chart_scale = ten(1146)
    chart_arm = ten(5) * chart_scale
    observation_radius = 10 * chart_arm
    chart_width = 100 * (10 * ten(203) + 1)
    chart_support = ten(150) * chart_width**4 / (2 * ten(-42))**4
    assert chart_support < chart_scale
    assert 10**15 * 103 * chart_support * e < 1
    assert chart_arm / 16 > 4 * chart_scale
    assert chart_arm / 1024 > ten(203)
    assert 8 * chart_arm + ten(8) < observation_radius < radius
    check_chart_noise(e, chart_scale, observation_radius)

    root_cut = 16 * h + 21 * radius * q
    root_cut += 15000 * (8 * ten(19) * e + 16 * nu) * ten(1761)
    assert root_cut < 17 * ten(-626)
    assert 2000 * ten(12) * ten(576) * root_cut < ten(-33)


if __name__ == "__main__":
    check_binary_support()
    check_physical_chart()
    check_pinning()
    check_shell()
    print("WP1--WP5 scalar budgets pass at e <= 10^-2540.")
