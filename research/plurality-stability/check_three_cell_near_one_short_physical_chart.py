#!/usr/bin/env python3
"""Replay the reduced physical chart and its composed noise threshold."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_short_collar import check_binary_support, check_chart_noise, ten


def check_physical_chart():
    cutoff_radius = 9
    half_width = Fraction(cutoff_radius, 16)
    annulus_end = Fraction(5, 2) * cutoff_radius
    chart_end = 23
    graph_radius = Fraction(229, 10)
    physical_radius = 24
    theta = 6 * ten(-12)
    depth = ten(-107) * theta

    assert annulus_end - 2 * cutoff_radius == Fraction(cutoff_radius, 2)
    assert half_width - ten(-4) > Fraction(cutoff_radius, 20)
    assert annulus_end**2 + half_width**2 < graph_radius**2
    assert (chart_end + depth)**2 + (12 * depth)**2 < physical_radius**2
    assert 6 * theta < ten(-3) and 1000 * theta < 64 * ten(-10)

    # exp(2.3) < 10, and the Gaussian phase-density budget on B_24.1.
    x = Fraction(23, 10)
    truncated = sum(x**j / factorial(j) for j in range(21))
    tail = x**21 / factorial(21) / (1 - x / 22)
    assert truncated + tail < 10
    assert Fraction(241, 10)**2 / (2 * x) < 127
    assert ten(-378) < ten(-128) * 9 * ten(-13) * depth**2


def check_composition():
    exponent = 2990
    e = ten(-exponent)
    chart_scale = ten(1146)
    chart_arm = ten(5) * chart_scale
    observation_radius = 10 * chart_arm
    chart_width = 100 * (10 * ten(203) + 1)
    chart_support = ten(150) * chart_width**4 / (2 * ten(-42))**4
    assert chart_support < chart_scale
    assert 10**15 * 103 * chart_support * e < 1
    assert chart_arm / 16 > 4 * chart_scale
    assert chart_arm / 1024 > ten(203)
    assert 8 * chart_arm + ten(8) < observation_radius
    check_chart_noise(e, chart_scale, observation_radius)

    # Coarse localization and junction position.
    assert 280 - Fraction(99, 200) * exponent <= -1200
    pivot = ten(-592)
    assert 16 * e < pivot
    assert ten(-1200) * 320 / (9 * ten(-13)) < pivot**2

    # The short launch and its force tolerance.
    radius = ten(1174)
    h = ten(-626)
    slope = ten(-12)
    alpha = slope * ten(-8)
    fine_fit = ten(-14) * alpha**2
    cut = ten(4)
    seed_slope = ten(-20) * slope
    seed_scale = max(cut, ten(220))
    support = ten(150) * (100 * (4 * seed_scale + 1))**4 / (2 * seed_slope)**4
    assert support < ten(1168)
    assert radius >= max(ten(90) / fine_fit**5, ten(6) * support)
    assert ten(16) * support * e < 1
    assert 2 * e * radius <= ten(-55) * fine_fit**2
    assert e * radius**2 <= ten(-35) * slope
    assert 4 * e * (8 * radius + 1) < ten(-14)
    force_error = 720 * seed_slope * cut**2 + ten(5) * e * radius
    force_error += 2 * ten(27) / radius**3
    force_error += ten(-190) + 20 * e * cut**2 + 4 * cut * e
    force_error += 50 * cut * factorial(100) / (cut**2 / 16)**100
    assert force_error < ten(-8) * slope

    # Local shell and centered gluing.
    q = ten(-166666)
    energy = 200 * slope**2 / radius + slope * (e * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-1181)
    assert root_bound**2 > local_energy
    budget = root_bound + radius * local_energy + e * radius**2 + radius**4 * q
    assert slope + budget < ten(-10)
    assert ten(10) * budget < h

    assert 2 * e * radius < ten(-17)
    assert 8 * e * pivot * radius < 1
    coefficient = 2 * ten(19) + 128 * (radius + 1) * (pivot + e * (radius + 1))
    assert observation_radius < radius
    root_cut = 6 * h + 8 * radius * q
    root_cut += 15000 * e * coefficient * ten(1761)
    assert root_cut < 7 * ten(-626)
    assert 2000 * ten(12) * ten(576) * root_cut < ten(-33)


if __name__ == "__main__":
    check_binary_support()
    check_physical_chart()
    check_composition()
    print("SP1--SP2: the shortened physical chart composes at e <= 10^-2990.")
