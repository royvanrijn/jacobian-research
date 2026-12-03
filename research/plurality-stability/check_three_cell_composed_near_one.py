#!/usr/bin/env python3
"""Check the chart and composed cutoff budgets using exact scalars."""

from fractions import Fraction
from math import factorial

from check_three_cell_uniform_volume_repair import check_coarse_example


def ten(power):
    return Fraction(10) ** power


def exp_upper(x, order):
    """Bound exp(x) from above when 0 <= x < order + 2."""
    assert 0 <= x < order + 2
    partial = sum(x**n / factorial(n) for n in range(order + 1))
    first_omitted = x**(order + 1) / factorial(order + 1)
    return partial + first_omitted / (1 - x / (order + 2))


def check_chart():
    ell = ten(-100)
    alpha, fit = ten(-5), ten(-23)
    density_factor = 9 * ten(-13)
    h_cut, mesoscopic_start = ten(7), ten(203)
    chart_scale = ten(1690)
    observation_radius, area_error = ten(6) * chart_scale, ten(-33)

    # Coarse density and winding, uniformly over the stated range of theta.
    assert exp_upper(Fraction(23, 10), 20) < 10
    assert Fraction(Fraction(721, 10)**2, Fraction(46, 10)) < 1131
    assert ten(-1145) < ten(-1132) * density_factor
    assert 4 * (6 * ten(-119)) < ell

    # MF1, MF8 and the deep-join margins.
    model_budget = (fit / 256)**2 / (2 * ten(20))
    assert ten(-72) < model_budget
    assert (16 * mesoscopic_start)**2 * model_budget**5 > ten(44)
    assert 16 * (456 * 10**8 + 67 * 101) * 2053**2 * ell < model_budget
    assert 16 * 2053 * 102 * ell < ten(-12)
    assert 102 * (8 + 1) * ell < ten(-14)
    assert fit < density_factor * alpha**2
    assert alpha * mesoscopic_start > 4
    assert Fraction(1, 10240) - (2 + Fraction(1, 1024)) * alpha > Fraction(1, 20000)
    assert Fraction(1, 10) - 4 * alpha > Fraction(1, 20)

    # Polynomial collar, RF1 tails and RF2 calibrations.
    assert 100 * (10 * mesoscopic_start + 1) < ten(207)
    assert 650 + 4 * 207 + 4 * 42 < 1690
    assert 10**15 * 103 * ten(1646) < chart_scale**10
    assert (100 * 16 * 20000**2)**100 < ten(1200)
    tail_cut = ten(1200) / h_cut**199
    assert tail_cut == ten(-193)
    beta_ratio = ten(-20)
    force_error = 2 * 10**6 * (
        101 * (100 * ell + 100 * ell**2 * beta_ratio)
        + 100 * ell * beta_ratio + 100 * tail_cut
    )
    assert force_error < ten(-88)
    noise = chart_scale**(-10)
    assert noise * (8 * observation_radius + 1) * 102 < ten(-14)
    seed_error = 1800 * ten(-42) * h_cut**2 + 10100 * noise * h_cut**2
    seed_error += 8 * h_cut * beta_ratio * noise + 1000 * tail_cut
    assert seed_error < 2 * ten(-25)
    central_calibration = 100 * area_error + 10100 * noise * observation_radius**2
    central_calibration += 8 * observation_radius * beta_ratio * noise + 1000 * tail_cut
    assert central_calibration < 2 * ten(-31)
    score_error = 100 * (101 * noise + noise**2 * (2 * observation_radius + 1))
    score_error += 256 * ten(7) * noise + area_error
    # 5(1000+1) exp(-1000^2/2) is bounded by the term of order 100.
    score_error += 5 * 1001 * Fraction(factorial(100), 500000**100)
    assert score_error < 2 * ten(-33)
    microscopic_normal_error = 1300000 * score_error
    assert microscopic_normal_error < Fraction(26, 10) * ten(-27)
    assert 6 * (4 * seed_error + 2 * central_calibration + force_error) < ten(-23)

    # Check the capacities of the starting binary and outer windows.
    central_radius = observation_radius / 10
    assert central_radius / 16 > 4 * chart_scale
    assert central_radius / 1024 > mesoscopic_start
    assert ell / (4096 * noise) > mesoscopic_start
    assert ell / (16 * noise) > 4 * chart_scale

    for theta in (ten(-21), 6 * ten(-12)):
        coarse_depth = ten(-107) * theta
        assert ell * theta / (2 * 10**6) > coarse_depth
        assert theta / 20 > ten(-23)
        assert theta / 10 + ten(-23) < theta
        assert coarse_depth + ell / 10**5 < ell / 10**4
        delta0 = 3 * theta
        assert 2 * delta0 < ten(-3)
        assert 2 * coarse_depth < delta0
        assert 4 * delta0 + Fraction(8, 45) * (4 * 19 * delta0 + 2 * coarse_depth) < 30 * delta0
        assert 4 * 55 * delta0 + 2 * coarse_depth < 1000 * theta
        assert 30 * delta0 < 1000 * theta
    print("BC1 chart scalar margins pass.")


def check_composition():
    coarse_target = 1383
    noise_power = 77851
    check_coarse_example(228, 11102, 22257, noise_power, 5548, coarse_target)

    theta = 6 * ten(-12)
    coarse_depth = ten(-107) * theta
    assert ten(-coarse_target) <= ten(-1145) * coarse_depth**2
    assert 1000 * theta < 64 * ten(-10)
    assert 1000 * theta < ten(-4)

    chart_power, observation_power, area_power = 1690, 1696, 33
    width_power = area_power + 5 + 2 * (observation_power + 1)
    annular_slope_power, launch_radius_power = 1728, 28500
    assert 2 * annular_slope_power >= width_power + 22
    fine_fit_power = 30 + 2 * annular_slope_power
    fine_onset_power = 90 + 5 * fine_fit_power
    seed_cut_power = 8 + annular_slope_power
    binary_support_power = 650 + 4 * (3 + seed_cut_power) + 4 * (30 + 3 * annular_slope_power)
    assert launch_radius_power > max(binary_support_power + 6, fine_onset_power, seed_cut_power + 6)
    assert noise_power >= max(binary_support_power + 16, 10 * chart_power, 18)
    assert noise_power - launch_radius_power > 56 + 2 * fine_fit_power
    assert noise_power - 2 * launch_radius_power >= 35 + annular_slope_power

    # NC1–NC2 and the central replacement conditions (AG17)–(AG19).
    assert launch_radius_power >= 17 + width_power
    assert noise_power - 2 * launch_radius_power > 30 + 2 * width_power
    assert launch_radius_power > observation_power + 1
    assert 3 * launch_radius_power >= 4 + width_power
    assert launch_radius_power >= 19
    assert 2 * noise_power > 2 * (11 + 2 * observation_power + area_power + 3) + 5 * launch_radius_power
    print(f"Composed cutoff budgets pass at 1-rho <= (1/2) * 10^-{2 * noise_power}.")


if __name__ == "__main__":
    check_chart()
    check_composition()
