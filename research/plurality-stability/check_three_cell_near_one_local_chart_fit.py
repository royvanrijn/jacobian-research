#!/usr/bin/env python3
"""Replay the local-window chart and its composed cutoff exactly."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_good_shell import check_chart_noise, ten


def check_local_chart_fit():
    noise = ten(-5552)
    height = ten(-900)
    slope = ten(-12)
    radius = ten(1820)
    observation_radius = ten(1696)
    test_radius = ten(8)

    # LC1 uses one seed, and estimates only the selected tangential cells.
    assert 8**2 * 20000 < 1132**2
    assert 8**2 * 600 < 196**2
    assert (2**2) * 2 * 360 * 180 == 720**2
    assert (2**2) * 3 * 2 * 360 * Fraction(32, 3) < 304**2
    assert 1132**2 + (196 + 720 + 304)**2 < 2000**2

    # Short-cut calibration and extension in place of large total-area fit.
    cut = ten(7)
    assert 3 * cut < test_radius
    chart_arm = observation_radius / 10
    assert 8 * chart_arm + test_radius < observation_radius
    # exp(-x) <= 100! / x^100 for x > 0.
    extra_tail = 8192 / cut * factorial(100) / (cut**2 / 64)**100
    assert extra_tail < ten(-190)
    short_error = 100 * ten(-33) + 10100 * noise * cut**2
    short_error += 8 * cut * ten(-20) * noise
    short_error += 1000 * cut * factorial(100) / (cut**2 / 16)**100
    short_error += extra_tail + Fraction(4, 5) * chart_arm * ten(-20) * noise
    assert short_error < 2 * ten(-31)

    # CB3 launch guards.
    alpha = slope * ten(-8)
    fine_fit = ten(-14) * alpha**2
    onset = ten(90) / fine_fit**5
    scale = ten(-55) * fine_fit**2
    first_cut = ten(8) / slope
    seed_slope = ten(-30) * slope**3
    seed_scale = max(first_cut, ten(220))
    support = ten(650) * (100 * (4 * seed_scale + 1))**4 / (2 * seed_slope)**4
    assert support < ten(1806)
    assert radius >= max(onset, ten(6) * support)
    assert noise * ten(16) * support < 1
    assert 2 * noise * radius <= scale
    assert noise * radius**2 <= ten(-35) * slope
    assert 4 * noise * (8 * radius + 1) < ten(-14)

    # GS1--GS2 with the same tail bound as the good-shell checker.
    q = ten(-166666)
    energy = 200 * slope**2 / radius + slope * (noise * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-1827)
    assert root_bound**2 > local_energy
    budget = root_bound + radius * local_energy + noise * radius**2 + radius**4 * q
    assert slope + budget < ten(-10)
    assert ten(10) * budget < height

    # GS3--GS6 and the final LC2 requirement.
    pivot_bound = ten(-684)
    assert Fraction(5552, 4) == 1383 + 5  # PSR1
    assert Fraction(5552, 8) == 684 + 10  # GS5
    assert 16 * noise < pivot_bound
    assert 8 * noise * pivot_bound * radius < 1
    coefficient = 2 * ten(19) + 128 * (radius + 1) * (
        pivot_bound + noise * (radius + 1)
    )
    assert 2 * noise * radius < ten(-17)
    assert radius >= ten(9) and observation_radius < radius
    root_cut = 6 * height + 8 * radius * q
    root_cut += 15000 * noise * coefficient * ten(2730)
    assert root_cut < ten(-899)
    area_factor = 2000 * ten(12) * ten(848)
    assert area_factor * root_cut < ten(-33)
    print("LC1--LC3: all numerical margins pass at e <= 10^-5552.")


if __name__ == "__main__":
    check_chart_noise(ten(-5552))
    check_local_chart_fit()
