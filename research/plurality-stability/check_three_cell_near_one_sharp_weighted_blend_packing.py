#!/usr/bin/env python3
"""Replay sharp smoothing, Gaussian-weighted packing and the local chart."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_fast_binary_fit import binary_fit_parameters, check_binary_chain_geometry
from check_three_cell_near_one_short_collar import check_binary_support, ten
from check_three_cell_near_one_short_physical_chart import check_physical_chart


def check_ternary_fit():
    K = 2053
    epsilon = ten(-17) / 256
    lam = epsilon**2 / (2 * ten(20))
    w = lam**2 / ten(8)
    t = lam / ten(11)
    delta = 1 / (16 * ten(127))
    tail = 4 * Fraction(22, 7) * K**2 * factorial(100) * 2**100 * delta**199 / w**200
    assert tail < lam
    assert delta <= t / 100
    gamma = Fraction(1, 200)
    assert (60000 / gamma + 15000) * delta < 6015000 * t
    assert Fraction(4, 3) * Fraction(22, 7) * 2049 + 3 * lam < 9000
    assert Fraction(12, 5) * 5 * 2051 < 30000
    ell0 = ten(-86) / (10 * 941 + 4)
    coefficient = (456 * 10**8 + 67 * (10 * 941 + 3)) * K**2
    assert 16 * ell0 * coefficient < lam


def check_packing():
    # The interval below e=10^-1330 is already covered by NT10.
    n_max = 1330
    M = 10 * (n_max + 1)
    ell0 = ten(-86) / (M + 4)
    e_max = ten(-940)
    a = e_max * ten(127)
    witness = 4 * (n_max + 1) * e_max
    assert 400 * (n_max + 1) < ten(127)
    assert a + witness < ell0 / 100
    assert witness + ell0 / 32 < ell0 / 16
    assert (M + 2) * ell0 / 32 < ten(-14)
    assert ell0 / 32 >= 4 * e_max
    assert 2 * 32**2 / (9 * ten(-13)) < 3 * ten(15)
    assert 4 * Fraction(22, 7) * 3 * ten(15) < 4 * ten(16)
    assert ten(16) / ell0**2 < ten(198)
    assert 40 * 4 * ten(254) + 10 + 40 + 8 < ten(257)
    assert ten(257) * e_max * (1 + ten(198) * ten(-8)) < Fraction(1, 2)

    # Reuse the PSR4 weighted expectation at n >= 940.
    n_min = 940
    assert 625 * (n_min + 1) <= n_min**2
    assert (5 * (n_min + 1))**200 < ten(n_min)
    assert Fraction(n_min + 2, n_min + 1)**200 < 10
    assert 2400 * ten(14) < ten(257)
    assert Fraction(160, 3) * ten(-(n_min + 1)) < 1

    # Quadratic perimeter stability and the Young-inequality refinement.
    assert ten(265) < (ten(133) - ten(5))**2
    assert ten(331)**2 * e_max < 1
    assert (3 * ten(133))**2 * ten(-1023) < ten(-378)**2


def check_local_chart(e, beta):
    chart_scale = ten(540)
    arm = ten(5) * chart_scale
    observation_radius = 10 * arm
    cut = ten(7)
    ell = ten(-100)
    alpha = ten(-5)
    tail_cut = ten(-193)
    area_error = ten(-33)
    assert e <= ten(-35) and 102 * e <= ten(-33)
    assert 4 * e < ten(-128)
    assert e * (8 * observation_radius + 1) * 102 < ten(-14)
    assert arm / 16 > 4 * chart_scale
    assert arm / 1024 > ten(203)
    assert 8 * arm + ten(8) < observation_radius
    assert 3 * cut + 1 < 4 * cut < ten(8) < arm / 16
    assert (1 - 2 * alpha)**2 > 6 * alpha**2
    assert Fraction(1, 200) - 2 * alpha > Fraction(1, 800)
    assert 4 * alpha < 1
    assert ell / (4096 * e) > ten(60)
    assert ell / (16 * e) > 4 * chart_scale

    score_error = 100 * (101 * e + e**2 * (2 * observation_radius + 1))
    score_error += 256 * ten(7) * e + area_error
    score_error += 5 * 1001 * Fraction(factorial(100), 500000**100)
    assert score_error < 2 * ten(-33)
    assert 1300000 * score_error < 26 * ten(-28)

    seed_error = 1800 * ten(-34) * cut**2 + 10100 * e * cut**2
    seed_error += 8 * cut * beta + 1000 * tail_cut
    assert seed_error < 2 * ten(-17)

    short_calibration = 100 * area_error + 10100 * e * cut**2
    short_calibration += 8 * cut * beta + 1000 * tail_cut
    short_calibration += Fraction(8192) / cut * factorial(100) / (cut**2 / 64)**100
    short_calibration += Fraction(2, 25) * arm * beta
    assert short_calibration < 2 * ten(-31)

    force_error = 2 * 10**6 * (
        101 * (100 * ell + 100 * ell**2 * ten(-20))
        + 100 * ell * ten(-20) + 100 * tail_cut
    )
    assert 6 * (4 * seed_error + 2 * short_calibration + force_error) < ten(-14)
    theta = 6 * ten(-12)
    assert ten(-14) < theta / 20
    assert theta / 10 + ten(-14) < theta


def check_launch(lam, start):
    e = ten(-1023)
    ell = ten(-100)
    radius = ten(550)
    chart_scale = ten(540)
    arm = ten(5) * chart_scale
    observation_radius = 10 * arm
    slope = ten(-12)
    assert observation_radius < radius
    upper_binary_scale = max(radius / 10**4, ell / (4096 * e), ell / (1024 * e))
    assert 4 * e * upper_binary_scale * 40**2 * (456 * 10**8 + 67 * 101) < lam
    assert 4 * e * upper_binary_scale * 40 * 102 <= ten(-12)

    chart_width = 100 * (10 * start + 1)
    chart_support = ten(150) * chart_width**4 / (2 * ten(-34))**4
    assert chart_support < chart_scale
    assert e * 10**15 * 103 * chart_support < 1
    seed_cut = ten(4)
    seed_slope = ten(-20) * slope
    launch_width = 100 * (4 * max(seed_cut, start) + 1)
    launch_support = ten(150) * launch_width**4 / (2 * seed_slope)**4
    assert launch_support < ten(528)
    assert radius >= max(ten(6) * launch_support, ten(360))
    assert 4 * launch_support < radius / 20
    assert e * ten(16) * launch_support < 1
    assert 2 * e * radius <= ten(-163)
    assert 4 * e * (8 * radius + 1) < ten(-14)
    force = 720 * seed_slope * seed_cut**2 + ten(5) * e * radius
    force += 2 * ten(27) / radius**3
    force += ten(-190) + 20 * e * seed_cut**2 + 4 * seed_cut * e
    force += 50 * seed_cut * factorial(100) / (seed_cut**2 / 16)**100
    assert force < ten(-8) * slope

    # Pivot and price are consequences of d <= 10^-378.
    pivot = ten(-181)
    mismatch = ten(-378)
    root_mismatch = ten(-189)
    assert mismatch * 320 / (9 * ten(-13)) < pivot**2
    assert 16 * e < pivot
    z_cut = 4000
    derivative_bound = 12000 + 402 + 3000 * z_cut**2
    score_bound = 400 * (1 + z_cut**2)
    variation = 4 * derivative_bound * root_mismatch * (root_mismatch + e)
    variation += 1100 * score_bound * (root_mismatch + e) + 819200 * ten(-666666)
    assert Fraction(3, 2) * ten(5) * variation / 2 < ten(-170)
    price = ten(-170) * e
    check_local_chart(e, price)

    # WP good-shell calibration and midpoint-weight pinning.
    h = ten(-55)
    q = ten(-166666)
    excitation = e * (pivot + e * radius) + price
    energy = 200 * slope**2 / radius + slope * (e * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-510)
    assert root_bound**2 > local_energy
    budget = root_bound + radius * local_energy + excitation * radius**2 + radius**4 * q
    assert slope + budget < ten(-10)
    assert ten(12) * budget < h
    eta = e**2
    nu = 2 * e * (pivot + e * radius / 8)
    Q = 3 * radius
    assert nu * Q + eta * Q**2 < Fraction(1, 4)
    assert (nu + eta * Q) * Q**2 < ten(-13)
    root_cut = 16 * h + 21 * radius * q
    root_cut += 15000 * (8 * ten(19) * e + 16 * nu) * ten(825)
    assert root_cut < 17 * ten(-55)
    assert 1460 * ten(16) * root_cut < ten(-33)


if __name__ == "__main__":
    check_binary_support()
    check_physical_chart()
    parameters = binary_fit_parameters()
    check_binary_chain_geometry(parameters[2])
    check_ternary_fit()
    check_packing()
    check_launch(*parameters[:2])
    print("ST1--ST2: sharp ternary fit and composition pass at e <= 10^-1023.")
