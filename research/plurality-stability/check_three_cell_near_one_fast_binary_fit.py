#!/usr/bin/env python3
"""Exact scalar checks for the binary fit and its smaller seed supports."""

from fractions import Fraction
from math import factorial

from check_three_cell_near_one_short_collar import check_binary_support, ten
from check_three_cell_near_one_short_physical_chart import check_physical_chart
from check_three_cell_near_one_oriented_local_chart import check_local_chart


def binary_fit_parameters():
    xi = ten(-17)
    alpha = Fraction(1, 100)
    epsilon = xi / 16
    lam = epsilon**2 / ten(12)
    w = lam / 1000
    start = ten(60)
    d = 1 / (4 * start)
    assert d <= ten(-6) * lam
    tail = ten(5) * factorial(10) * 2**10 * d**19 / w**20
    assert tail < lam / 10
    assert Fraction(22, 7) * 33 + 2 * lam < 104
    assert Fraction(22, 7) * 34 + 2 * lam < 107
    assert Fraction(12, 5) * (Fraction(4, 5) * Fraction(22, 7) * 34 + 2 * lam) < 300
    mean = (104 + (30150 * d + 214 * w) / lam) / 30
    assert mean < Fraction(18, 5)
    assert 4 * (1 - 2 * alpha) > Fraction(18, 5)
    assert 4 * Fraction(18, 5) < 15
    assert 15 * lam + 300 * w < 16 * lam
    assert 4 * (100 * lam) * 20000 * 40**3 < epsilon**2
    assert xi < 9 * ten(-13) * alpha**2 and alpha * start >= 4
    return lam, start, alpha


def check_binary_chain_geometry(alpha):
    launch_top = Fraction(1, 10**4)
    cross_top = Fraction(1, 1024)
    outer_top = Fraction(1, 4096)
    assert 160 * launch_top < Fraction(1, 20)
    assert 160 * cross_top < Fraction(1, 2)
    assert 160 * outer_top < Fraction(1, 16)
    assert Fraction(1, 10) - 4 * alpha > Fraction(1, 20)
    assert (Fraction(1, 10) - alpha) * launch_top - 2 * ten(-20) > Fraction(1, 2 * 10**5)
    assert (Fraction(1, 10) - alpha) * cross_top - 2 * ten(-5) > Fraction(1, 20000)
    assert Fraction(1, 10) - alpha - 4096 * 6 * ten(-19) > Fraction(1, 20)
    assert Fraction(1, 10) + 2 * (Fraction(1, 10) + alpha) < 2


def check_launch_and_chart(lam, start):
    e = ten(-1330)
    ell = ten(-100)
    radius = ten(580)
    chart_scale = ten(570)
    arm = ten(5) * chart_scale
    observation_radius = 10 * arm
    assert observation_radius < radius
    assert arm / 16 > 4 * chart_scale
    assert arm / 1024 > ten(203) > start
    assert ell / (4096 * e) > start
    upper_binary_scale = max(radius / 10**4, ell / (4096 * e), ell / (1024 * e))
    assert 4 * e * upper_binary_scale * 40**2 * (456 * 10**8 + 67 * 101) < lam
    assert 4 * e * upper_binary_scale * 40 * 102 <= ten(-12)
    assert 102 * e <= ten(-33)

    chart_width = 100 * (10 * start + 1)
    chart_support = ten(150) * chart_width**4 / (2 * ten(-42))**4
    assert chart_support < chart_scale
    assert e * 10**15 * 103 * chart_support < 1

    slope = ten(-12)
    seed_cut = ten(4)
    seed_slope = ten(-20) * slope
    launch_width = 100 * (4 * max(seed_cut, start) + 1)
    launch_support = ten(150) * launch_width**4 / (2 * seed_slope)**4
    assert launch_support < ten(528)
    assert radius >= max(ten(6) * launch_support, ten(360))
    assert 4 * launch_support < radius / 20
    assert e * ten(16) * launch_support < 1
    assert 2 * e * radius <= ten(-163)
    assert e * radius**2 <= ten(-35) * slope

    # Short-launch force budget, including exactly bounded tails.
    tail = 50 * seed_cut * factorial(100) / (seed_cut**2 / 16)**100
    seed = 720 * seed_slope * seed_cut**2 + ten(5) * e * radius
    seed += 2 * ten(27) / radius**3
    seed += ten(-190) + 20 * e * seed_cut**2 + 4 * seed_cut * e + tail
    assert seed < ten(-8) * slope

    # PSR4, the physical chart, and CF4 price at cutoff 4000.
    assert 280 - Fraction(99, 200) * 1330 < -378
    pivot = ten(-181)
    mismatch = ten(-378)
    assert mismatch * 320 / (9 * ten(-13)) < pivot**2
    assert 16 * e < pivot
    root_mismatch = ten(-189)
    z_cut = 4000
    derivative_bound = 12000 + 402 + 3000 * z_cut**2
    score_bound = 400 * (1 + z_cut**2)
    variation = 4 * derivative_bound * root_mismatch * (root_mismatch + e)
    variation += 1100 * score_bound * (root_mismatch + e) + 819200 * ten(-666666)
    assert Fraction(3, 2) * ten(5) * variation / 2 < ten(-170)
    price = ten(-170) * e
    # The earlier, larger chart's local score and short-cut scalar guards
    # remain sufficient here. The smaller supports are checked above.
    check_local_chart(e, price)

    # WP4--WP5 good shell and WP3 local-fit energy budget.
    h = ten(-55)
    q = ten(-166666)
    excitation = e * (pivot + e * radius) + price
    energy = 200 * slope**2 / radius + slope * (e * radius + radius**2 * q)
    local_energy = 480 * 10**5 * energy / radius
    root_bound = ten(-586)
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
    root_cut += 15000 * (8 * ten(19) * e + 16 * nu) * ten(870)
    assert root_cut < 17 * ten(-55)
    assert 1460 * ten(16) * root_cut < ten(-33)


if __name__ == "__main__":
    check_binary_support()
    check_physical_chart()
    parameters = binary_fit_parameters()
    check_binary_chain_geometry(parameters[2])
    check_launch_and_chart(*parameters[:2])
    print("FB1 and shortened launch margins pass at e <= 10^-1330.")
