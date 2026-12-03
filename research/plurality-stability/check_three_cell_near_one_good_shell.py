#!/usr/bin/env python3
"""Replay the good-shell launch and microscopic comparison with exact scalars."""

from fractions import Fraction
from math import factorial


def ten(power):
    return Fraction(10) ** power


def check_chart_noise(noise):
    # The noise-independent BC1 checks are in the composed checker.
    ell = ten(-100)
    h_cut, mesoscopic_start = ten(7), ten(203)
    chart_scale = ten(1690)
    observation_radius, area_error = ten(1696), ten(-33)
    beta_ratio = ten(-20)
    tail_cut = ten(-193)

    assert noise <= ten(-35)  # CF2, CF5
    assert 102 * noise <= ten(-33)  # JD1, SL4, RF1, RF2
    assert ten(-128) >= 4 * noise  # JD1 at the smallest BC1 coarse depth
    assert 10**15 * 103 * ten(1646) * noise < 1  # BP2
    assert noise * (8 * observation_radius + 1) * 102 < ten(-14)
    seed_error = 1800 * ten(-42) * h_cut**2 + 10100 * noise * h_cut**2
    seed_error += 8 * h_cut * beta_ratio * noise + 1000 * tail_cut
    assert seed_error < 2 * ten(-25)
    calibration_error = 100 * area_error + 10100 * noise * observation_radius**2
    calibration_error += 8 * observation_radius * beta_ratio * noise + 1000 * tail_cut
    assert calibration_error < 2 * ten(-31)
    score_error = 100 * (101 * noise + noise**2 * (2 * observation_radius + 1))
    score_error += 256 * ten(7) * noise + area_error
    score_error += 5 * 1001 * Fraction(factorial(100), 500000**100)
    assert score_error < 2 * ten(-33)
    assert 1300000 * score_error < 26 * ten(-28)

    force_error = 2 * 10**6 * (
        101 * (100 * ell + 100 * ell**2 * beta_ratio)
        + 100 * ell * beta_ratio + 100 * tail_cut
    )
    assert 6 * (4 * seed_error + 2 * calibration_error + force_error) < ten(-23)

    assert ell / (4096 * noise) > mesoscopic_start
    assert ell / (16 * noise) > 4 * chart_scale
    assert ten(-1383) < ten(-1145) * (6 * ten(-119))**2


def check_launch(noise_power=11750, centered=False):
    e = ten(-noise_power)
    radius = ten(3320)
    collar_slope = ten(-137)
    alpha = ten(-8) * collar_slope
    fit = ten(-14) * alpha**2
    start = ten(90) / fit**5
    physical_scale = ten(-55) * fit**2

    # CB3 calibration and launch smallness.
    seed_cut = ten(8) / collar_slope
    seed_slope = ten(-30) * collar_slope**3
    seed_scale = max(seed_cut, ten(220))
    binary_support = ten(650) * (100 * (4 * seed_scale + 1))**4 / (2 * seed_slope)**4
    assert binary_support < ten(3306)
    assert radius >= max(start, ten(6) * binary_support)
    assert e <= 1 / (ten(16) * binary_support)
    assert 2 * e * radius <= physical_scale
    assert e * radius**2 <= ten(-35) * collar_slope
    assert 4 * e * (8 * radius + 1) < ten(-14)

    # GS1--GS2. Since exp(3)>10, exp(-500000)<10^-166666.
    assert sum(Fraction(3**n, factorial(n)) for n in range(4)) > 10
    q = ten(-166666)
    energy = 200 * collar_slope**2 / radius
    energy += collar_slope * (e * radius + radius**2 * q)
    assert energy < ten(-3591)
    local_energy = 480 * 10**5 * energy / radius
    assert local_energy < ten(-6903)
    root_upper = ten(-3451)
    assert root_upper**2 > local_energy
    budget = root_upper + radius * local_energy + e * radius**2 + radius**4 * q

    observation_radius, target_area = ten(1696), ten(-33)
    h = target_area / (ten(5) * (1 + observation_radius)**2)
    assert h >= ten(-3432)
    assert collar_slope + budget < ten(-10)
    assert ten(10) * budget < h

    # AG17 and GS3--GS4 at the original pivot.
    assert 2 * radius * e < ten(-17)
    assert 3 * e < ten(-6)
    assert radius >= ten(9) and observation_radius < radius
    assert 1 + 10**4 + Fraction(101, 100) * (2 * 10**4) < 2 * 10**5
    assert radius / ten(6) >= 10**3
    repair_coefficient = 2 * ten(19) + 96 * (radius + 1)
    assert repair_coefficient <= 1000 * radius
    assert 15000**2 > 8 * 10**6 * 3**3
    assert 1460 * 8 * observation_radius**2 * radius * q < target_area / 1000
    assert 1460 * 6 * observation_radius**2 * h < target_area / 10
    assert 1460 * 15000 * 1000 < ten(11)
    if centered:
        # GS5 follows from PSR1 and the JD1 ball at an actual triple.
        assert ten(5) * 320 / (9 * ten(-13)) < ten(20)
        assert 16 * e <= ten(-1302)
        assert 8 * (1302 + 10) <= noise_power
        assert Fraction(noise_power, 4) >= 1383 + 5
        pivot_bound = ten(-1302)
        assert 8 * e * pivot_bound * radius < 1
        coefficient = 2 * ten(19) + 128 * (radius + 1) * (
            pivot_bound + e * (radius + 1)
        )
        repair = 1460 * 15000 * e * observation_radius**2 * ten(4980) * coefficient
        assert repair < target_area / 1000
    else:
        assert ten(11) * e * observation_radius**2 * ten(8300) <= ten(-47)
        assert ten(-47) < target_area / 1000
    return e


if __name__ == "__main__":
    check_chart_noise(check_launch())
    check_chart_noise(check_launch(10500, centered=True))
    print("CB3, GS1–GS6 and BC1 pass at e <= 10^-10500 using PSR1.")
