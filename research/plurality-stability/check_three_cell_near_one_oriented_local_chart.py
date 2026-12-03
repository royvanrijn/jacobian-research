#!/usr/bin/env python3
"""Exact scalar checks for the local-orientation chart and its composed cutoff."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_short_collar import check_binary_support, ten
from check_three_cell_near_one_short_physical_chart import check_physical_chart


def exponential_tail(argument, order=100):
    """Use exp(-x) <= order! / x**order, with an exact argument."""
    argument = Fraction(argument)
    assert argument > 0
    return Fraction(factorial(order), 1) / argument**order


def check_pivot_price(e):
    assert 280 - Fraction(99, 200) * 2070 < -744
    d = ten(-744)
    assert d < ten(-378) and d < ten(-119)  # SP1, CF2 and CF5
    pivot = ten(-364)
    assert 16 * e < pivot
    assert d * 320 / (9 * ten(-13)) < pivot**2

    z_cut = 4000
    lam = ten(-372) + e
    derivative_bound = 12000 + 402 + 3000 * z_cut**2
    score_bound = 400 * (1 + z_cut**2)
    variation = 4 * derivative_bound * ten(-372) * lam
    variation += 1100 * score_bound * lam + 819200 * ten(-666666)
    assert Fraction(3, 2) * ten(5) * variation / 2 < ten(-353)
    return pivot, e * ten(-353)


def check_launch(e, pivot, beta):
    slope = ten(-12)
    alpha = slope * ten(-8)
    fine_fit = ten(-14) * alpha**2
    radius = ten(1174)
    h = ten(-55)
    seed_cut = ten(4)
    seed_slope = ten(-20) * slope
    seed_scale = max(seed_cut, ten(220))
    support = ten(150) * (100 * (4 * seed_scale + 1))**4 / (2 * seed_slope)**4
    assert support < ten(1168)
    assert radius >= max(ten(90) / fine_fit**5, ten(6) * support)
    assert ten(16) * support * e < 1
    assert 2 * e * radius <= ten(-55) * fine_fit**2
    assert 4 * e * (8 * radius + 1) < ten(-14)
    direct_force_error = 720 * seed_slope * seed_cut**2 + ten(5) * e * radius
    direct_force_error += 2 * ten(27) / radius**3
    direct_force_error += ten(-190) + 20 * e * seed_cut**2 + 4 * seed_cut * e
    direct_force_error += 50 * seed_cut * exponential_tail(seed_cut**2 / 16)
    assert direct_force_error < ten(-8) * slope
    assert e * radius < ten(-20)

    eps = e * (pivot + e * radius) + beta
    q = ten(-166666)
    energy = 200 * slope**2 / radius + slope * (e * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-1000)
    assert root_bound**2 > local_energy
    budget = root_bound + radius * local_energy + eps * radius**2 + radius**4 * q
    assert slope + budget < ten(-10)
    assert ten(12) * budget < h

    support_radius = 3 * radius
    apex = pivot + e * radius / 8
    nu = 2 * e * apex
    eta = e**2
    assert apex < Fraction(1, 2)
    assert nu * support_radius + eta * support_radius**2 < Fraction(1, 4)
    assert (nu + eta * support_radius) * support_radius**2 < ten(-13)
    assert 2 * radius * e < ten(-17)
    assert ten(1152) < radius  # The pinned replacement contains every fit disk.

    root_cut = 16 * h + 21 * radius * q
    root_cut += 15000 * (8 * ten(19) * e + 16 * nu) * ten(1761)
    assert root_cut < 17 * ten(-55)
    assert 1460 * ten(16) * root_cut < ten(-33)


def check_local_chart(e, beta):
    chart_scale = ten(1146)
    arm = ten(5) * chart_scale
    observation_radius = 10 * arm
    test_radius = ten(8)
    cut_half_length = ten(7)
    ell = ten(-100)
    alpha = ten(-5)
    tail_cut = ten(-193)
    area_error = ten(-33)
    chart_width = 100 * (10 * ten(203) + 1)
    chart_support = ten(150) * chart_width**4 / (2 * ten(-42))**4
    assert chart_support < chart_scale
    assert 10**15 * 103 * chart_support * e < 1
    assert e <= ten(-35) and 102 * e <= ten(-33)
    assert 4 * e < ten(-128)
    assert e * (8 * observation_radius + 1) * 102 < ten(-14)
    assert arm / 16 > 4 * chart_scale
    assert arm / 1024 > ten(203)
    assert 8 * arm + test_radius < observation_radius
    assert 3 * cut_half_length + 1 < 4 * cut_half_length < test_radius < arm / 16
    assert area_error < 16 * 9 * ten(-13)  # The actual incident labels occur.
    assert area_error < 16  # A model spectator sector would contribute 16 pi/3.
    # On the degree circle |x-q| >= 2 D(1-2 alpha). The model
    # score range must exceed the allowance 2 sqrt(3) alpha D.
    assert (1 - 2 * alpha)**2 > 6 * alpha**2
    assert Fraction(1, 200) - 2 * alpha > Fraction(1, 800)
    assert 4 * alpha < 1
    assert ell / (4096 * e) > ten(203)
    assert ell / (16 * e) > 4 * chart_scale

    shifted_weight_and_price = 100 * (101 * e + e**2 * (2 * observation_radius + 1))
    shifted_weight_and_price += 256 * ten(7) * e
    score_error = shifted_weight_and_price + area_error
    score_error += 5 * 1001 * Fraction(factorial(100), 500000**100)
    assert score_error < 2 * ten(-33)
    normal_error = 26 * ten(-28)
    assert 1300000 * score_error < normal_error
    assert 2 * normal_error + normal_error**2 < Fraction(1, 2)
    assert Fraction(1, 2)**2 < Fraction(3, 4)  # The reference determinant squared.
    slope = 6 * ten(-27)
    assert normal_error / (1 - normal_error**2 / 2) < slope

    # The binary square is in the spectator-free ball. Along the
    # appended cut, a radius |t|/2 disk stays inside the square and
    # does not touch the graph of slope at most 6*10^-27.
    half_width = arm / 32
    extended_half_length = arm / 100
    assert 2 * half_width**2 < (arm / 16)**2
    assert extended_half_length + extended_half_length / 2 + 1 < half_width
    assert (1 - Fraction(1, cut_half_length))**2 > (1 + slope**2) / 4

    seed_error = 1800 * ten(-42) * cut_half_length**2
    seed_error += 10100 * e * cut_half_length**2 + 8 * cut_half_length * beta
    seed_error += 1000 * tail_cut
    assert seed_error < 2 * ten(-25)
    short_calibration = 100 * area_error + 10100 * e * cut_half_length**2
    short_calibration += 8 * cut_half_length * beta + 1000 * tail_cut
    extension_tail = Fraction(8192) / cut_half_length
    extension_tail *= exponential_tail(cut_half_length**2 / 64)
    assert extension_tail < ten(-190)
    short_calibration += extension_tail + 8 * extended_half_length * beta
    assert short_calibration < 2 * ten(-31)

    force_error = 2 * 10**6 * (
        101 * (100 * ell + 100 * ell**2 * ten(-20))
        + 100 * ell * ten(-20) + 100 * tail_cut
    )
    assert 6 * (4 * seed_error + 2 * short_calibration + force_error) < ten(-23)


if __name__ == "__main__":
    check_binary_support()
    check_physical_chart()
    noise = ten(-2070)
    position, prices = check_pivot_price(noise)
    check_launch(noise, position, prices)
    check_local_chart(noise, prices)
    print("OL1--OL2: local-orientation chart and weighted launch pass at e <= 10^-2070.")
