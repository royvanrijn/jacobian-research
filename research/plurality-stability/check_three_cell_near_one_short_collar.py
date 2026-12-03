#!/usr/bin/env python3
"""Replay the short binary collar and centered microscopic launch."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_good_shell import ten


def exp_partial(x, order):
    return sum(x**n / factorial(n) for n in range(order + 1))


def check_binary_support():
    # SL2 uses L=6 and e U <= 1. Bound exp(72) by 21^24.
    partial = exp_partial(Fraction(3), 15)
    next_term = Fraction(3**16, factorial(16))
    assert partial + next_term / (1 - Fraction(3, 17)) < 21
    assert 21**24 < ten(32)
    g = 9 * ten(-10)
    factor = 65536 * 4 * ten(32) * (4 * ten(7) + 2 * ten(47) / g**2) / g**2
    assert factor < ten(125)
    assert ten(125 - 150) < ten(-16)
    assert 4 * ten(15) < ten(150 - 25)

    # Close tracks must meet; distinct measured strips do not overlap.
    assert Fraction(42, 10) < Fraction(3, 100) * 200
    assert Fraction(42, 10) * Fraction(101, 100) < 5
    assert Fraction(21, 10) < Fraction(12, 5)
    assert Fraction(95, 100) + Fraction(3, 200) < Fraction(97, 100)
    assert Fraction(97, 100)**2 + (4 * ten(-6) + Fraction(21, 2000))**2 < Fraction(98, 100)**2

    # Gaussian cut at two tracks, via rational density and tail bounds.
    phi_zero_lower, phi_zero_upper = 398 * ten(-3), Fraction(2, 5)
    assert phi_zero_lower**2 * (Fraction(44, 7)) < 1
    assert phi_zero_upper**2 * Fraction(25, 4) == 1
    exponential = exp_partial(Fraction(2), 8)
    assert phi_zero_upper / exponential < 55 * ten(-3)
    assert 2 * phi_zero_upper / (3 * exp_partial(Fraction(9, 2), 8)) < ten(-2)
    cut_lower = Fraction(19, 10) * (
        Fraction(99, 100) * 2 * (phi_zero_lower - 55 * ten(-3)) - ten(-2)
    )
    assert cut_lower > Fraction(127, 100)
    assert 2 * cut_lower > Fraction(252, 100)


def check_chart_noise(noise, chart_scale, observation_radius):
    # BC1 uses the same physical windows and smaller noise-coordinate radii.
    ell = ten(-100)
    tail_cut = ten(-193)
    beta_ratio = ten(-20)
    cut = ten(7)
    area_error = ten(-33)
    assert noise <= ten(-35) and 102 * noise <= ten(-33)
    assert 4 * noise < ten(-128)
    assert noise * (8 * observation_radius + 1) * 102 < ten(-14)
    seed_error = 1800 * ten(-42) * cut**2 + 10100 * noise * cut**2
    seed_error += 8 * cut * beta_ratio * noise + 1000 * tail_cut
    assert seed_error < 2 * ten(-25)

    calibration_error = 100 * area_error + 10100 * noise * observation_radius**2
    calibration_error += 8 * observation_radius * beta_ratio * noise
    calibration_error += 2000 * tail_cut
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
    assert ell / (4096 * noise) > ten(203)
    assert ell / (16 * noise) > 4 * chart_scale
    assert ten(-1383) < ten(-1145) * (6 * ten(-119))**2


def check_launch():
    e = ten(-3360)
    slope = ten(-12)
    alpha = slope * ten(-8)
    fine_fit = ten(-14) * alpha**2
    radius = ten(1185)
    h = ten(-900)
    pivot_bound = ten(-684)
    first_cut = ten(4)
    seed_slope = ten(-20) * slope
    seed_scale = max(first_cut, ten(220))
    support = ten(150) * (100 * (4 * seed_scale + 1))**4 / (2 * seed_slope)**4
    assert support < ten(1170)
    assert radius >= max(ten(90) / fine_fit**5, ten(6) * support)
    assert ten(16) * support * e < 1
    assert 2 * e * radius <= ten(-55) * fine_fit**2
    assert e * radius**2 <= ten(-35) * slope
    assert 4 * e * (8 * radius + 1) < ten(-14)

    cut_tail = Fraction(factorial(100) * 6400**100, first_cut**199)
    assert cut_tail <= ten(-196)
    assert 8000 * cut_tail < ten(-190)
    force_error = 720 * seed_slope * first_cut**2 + ten(5) * e * radius
    force_error += 2 * ten(27) / radius**3
    force_error += ten(-190) + 20 * e * first_cut**2 + 4 * first_cut * e
    force_error += 50 * first_cut * factorial(100) / (first_cut**2 / 16)**100
    assert force_error < ten(-8) * slope

    # GS2--GS6 and LC2 with the reduced launch radius.
    q = ten(-166666)
    energy = 200 * slope**2 / radius + slope * (e * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-1192)
    assert root_bound**2 > local_energy
    budget = root_bound + radius * local_energy + e * radius**2 + radius**4 * q
    assert slope + budget < ten(-10)
    assert ten(10) * budget < h

    assert 16 * e < pivot_bound
    assert ten(-1383) * 320 / (9 * ten(-13)) < pivot_bound**2
    assert 8 * e * pivot_bound * radius < 1
    coefficient = 2 * ten(19) + 128 * (radius + 1) * (
        pivot_bound + e * (radius + 1)
    )
    assert 2 * e * radius < ten(-17)
    assert radius >= ten(9) + 1

    # The gluing ball must also contain the entire chart observation window.
    chart_scale = ten(1160)
    chart_arm = ten(5) * chart_scale
    observation_radius = 10 * chart_arm
    initial_chart_width = 100 * (10 * ten(203) + 1)
    chart_support = ten(150) * initial_chart_width**4 / (2 * ten(-42))**4
    assert chart_support < ten(1146) < chart_scale
    assert 10**15 * 103 * chart_support * e < 1
    check_chart_noise(e, chart_scale, observation_radius)
    assert chart_arm / 16 > 4 * chart_scale
    assert chart_arm / 1024 > ten(203)
    assert 8 * chart_arm + ten(8) < observation_radius
    assert observation_radius < radius
    root_cut = 6 * h + 8 * radius * q
    root_cut += 15000 * e * coefficient * ten(1778)
    assert root_cut < ten(-899)
    area_factor = 2000 * ten(12) * ten(583)
    assert area_factor * root_cut < ten(-33)
    print("SC1--SC2 and LC2 pass at e <= 10^-3360, under the stated coarse input.")


if __name__ == "__main__":
    check_binary_support()
    check_launch()
