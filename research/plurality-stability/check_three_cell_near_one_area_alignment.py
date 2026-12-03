#!/usr/bin/env python3
"""Replay the area alignment, shorter binary scales, and near-one composition."""

from fractions import Fraction as F
from math import factorial
from check_three_cell_near_one_sharp_weighted_blend_packing import check_ternary_fit
from check_three_cell_near_one_short_collar import check_binary_support, ten
from check_three_cell_near_one_short_physical_chart import check_physical_chart

COARSE_DENSITY = 9 * ten(-13)
BINARY_ALPHA = F(1, 100)
BINARY_XI = 8 * ten(-17)
BINARY_SCALE = ten(52)
NEAR_PATCH = ten(-100)
FAR_PATCH = ten(-70)
NORMAL_ERROR = ten(-14)
NORMAL_TARGET = 6 * ten(-12)
BINARY_CUT = ten(4)
CENTRAL_CUT = ten(7)
MICROSCOPIC_MISMATCH = ten(-33)
LAUNCH_RADIUS = F(13, 10) * ten(480)
CHART_SCALE = ten(463)
ARM = ten(5) * CHART_SCALE
OBSERVATION_RADIUS = 10 * ARM
LAUNCH_SLOPE = ten(-12)
LAUNCH_SEED = ten(-31)
CHART_SEED = 2 * ten(-27)
PI_UPPER = F(22, 7)


def positive_exp_tail(x, degree=100):
    return factorial(degree) / x**degree


def check_coarse_start(e):
    radius = 24
    fit_error = ten(-74)
    mesh = ten(-210)
    physical_size = 16 * mesh
    lam = (fit_error / 256)**2 / (2 * ten(20))
    assert (2 * radius / mesh).denominator == 1
    assert mesh * (radius + 1) <= F(1, 100)
    assert (7 * ten(19) + 67 * (1 + 2 * radius)) * 2053**2 * physical_size <= lam
    assert (e / physical_size)**2 <= lam**5 / ten(44)
    assert 2053 * physical_size * (1 + 2 * radius) <= ten(-17)
    assert 2053 * physical_size <= ten(-22)
    smoothing_length = ten(-37) * mesh
    assert e <= smoothing_length
    assert 100 * (radius + 1) * smoothing_length <= 1

    tail = F(10, 27)**((radius - 1)**2 // 2)
    mass_error = 4 * radius**2 * fit_error + tail
    mass_error_root_upper = ten(-34)
    assert mass_error <= mass_error_root_upper**2
    smoothing_error = 100 * (radius + 1) * smoothing_length
    smoothing_error += 6000 * e**2 / smoothing_length**3
    perimeter_error = smoothing_error + 10**6 * (radius + 1) * ten(-37)
    perimeter_error += 10 * radius * tail + 34 * mass_error_root_upper
    assert mass_error <= F(1, 12) and smoothing_error <= 1
    assert 2 * mass_error < ten(-8)
    assert ten(7) * perimeter_error < (ten(-8) - 2 * mass_error)**2


def check_sharp_packing(e, n_min):
    assert e == ten(-n_min)
    assert n_min < 1023
    n_max = 1023
    M = 10 * (n_max + 1)
    ell0 = ten(-86) / (M + 4)
    first_radius = 10 * (n_min + 1)
    first_ell = ten(-86) / (first_radius + 4)
    ternary_lambda = (ten(-17) / 256)**2 / (2 * ten(20))
    first_transfer = 16 * first_ell * (456 * 10**8 + 67 * (first_radius + 3)) * 2053**2
    assert first_transfer < ternary_lambda
    a = e * ten(127)
    witness = 4 * (n_max + 1) * e
    assert 400 * (n_max + 1) < ten(127)
    assert a + witness < ell0 / 100
    assert witness + ell0 / 32 < ell0 / 16
    assert (M + 2) * ell0 / 32 < ten(-14)
    assert ell0 / 32 >= 4 * e
    assert 2 * 32**2 / COARSE_DENSITY < 3 * ten(15)
    assert 4 * PI_UPPER * 3 * ten(15) < 4 * ten(16)
    assert ten(16) / ell0**2 < ten(198)
    assert 40 * 4 * ten(254) + 10 + 40 + 8 < ten(257)
    assert ten(257) * e * (1 + ten(198) * ten(-8)) < F(1, 2)
    assert 625 * (n_min + 1) <= n_min**2
    assert (5 * (n_min + 1))**200 < ten(n_min)
    assert F(n_min + 2, n_min + 1)**200 < 10
    assert 2400 * ten(14) < ten(257)
    assert F(160, 3) * ten(-(n_min + 1)) < 1

    assert ten(265) < (ten(133) - ten(5))**2
    assert ten(331)**2 * e < 1


def check_binary_fit():
    epsilon = BINARY_XI / 16
    lam = epsilon**2 / ten(12)
    w = lam / 1000
    delta = 1 / (4 * BINARY_SCALE)
    assert delta <= ten(-6) * lam
    tail = ten(5) * positive_exp_tail(w**2 / (2 * delta**2)) / delta
    assert tail < lam / 10
    assert PI_UPPER * 33 + 2 * lam < 104
    assert PI_UPPER * 34 + 2 * lam < 107
    assert F(12, 5) * (F(4, 5) * PI_UPPER * 34 + 2 * lam) < 300
    assert (104 + (30150 * delta + 214 * w) / lam) / 30 < F(18, 5)
    assert 4 * (1 - 2 * BINARY_ALPHA) > F(18, 5)
    assert 15 * lam + 300 * w < 16 * lam
    assert 4 * 100 * lam * 20000 * 40**3 < epsilon**2
    assert BINARY_XI < COARSE_DENSITY * BINARY_ALPHA**2 and BINARY_ALPHA * BINARY_SCALE >= 4
    return lam


def check_patches(e, mismatch):
    alpha = ten(-5)
    theta = NORMAL_TARGET
    assert (1 - 2 * alpha)**2 > 6 * alpha**2
    assert F(1, 200) - 2 * alpha > F(1, 800)
    assert 4 * alpha < 1
    for patch, density_floor in ((NEAR_PATCH, ten(-2)), (FAR_PATCH, ten(-128))):
        depth = 4 * ten(-6) * patch
        test_radius = patch / 20000
        assert 4 * e < depth
        assert depth + 16 * patch < ten(-2)
        assert 4 * depth < patch
        assert mismatch < density_floor * COARSE_DENSITY * depth**2
        assert mismatch < density_floor * (theta / 10 - 4 * NORMAL_ERROR) * test_radius**2
        assert sqrt_two_upper() * test_radius < patch / ten(4)
        assert F(1, 10) - BINARY_ALPHA - 2 * 4096 * depth / patch > F(1, 20)
        assert patch / (4096 * e) > BINARY_SCALE
        assert patch / (16 * e) > 4 * CHART_SCALE
    assert 2 * 4 * ten(-6) * NEAR_PATCH + NEAR_PATCH / 100 + NEAR_PATCH / 10**4 < NEAR_PATCH / 2
    assert theta / 10 + NORMAL_ERROR < theta
    assert (16 * NEAR_PATCH + 4 * ten(-6) * NEAR_PATCH) < ten(-2)
    assert (16 * FAR_PATCH + 4 * ten(-6) * FAR_PATCH) < ten(-2)
    assert F(160, 10**4) < F(1, 20)
    assert F(160, 1024) < F(1, 2)
    assert F(160, 4096) < F(1, 16)
    assert F(1, 10) - 4 * BINARY_ALPHA > F(1, 20)
    assert (F(1, 10) - BINARY_ALPHA) / 10**4 - 2 * ten(-20) > F(1, 2 * 10**5)
    assert (F(1, 10) - BINARY_ALPHA) / 1024 - 2 * alpha > F(1, 20000)
    assert F(1, 10) + 2 * (F(1, 10) + BINARY_ALPHA) < 2


def sqrt_two_upper():
    return F(3, 2)


def collar_support(half_width, slope):
    # exp(72) < 10^32 follows from the Taylor bound at 9/4.
    x = F(9, 4)
    terms = sum(x**j / factorial(j) for j in range(18))
    assert terms + x**18 / (factorial(18) * (1 - x / 19)) < 10
    gradient_floor = 9 * ten(-10)
    factor = 65536 * PI_UPPER * ten(32) / gradient_floor**2
    factor *= 4 * ten(7) + 2 * ten(47) / gradient_floor**2
    assert factor < ten(121)
    return ten(137) * (100 * (half_width + 1))**4 / slope**4


def check_local_chart(e, beta):
    assert e <= ten(-35) and 102 * e <= ten(-33)
    assert e * (8 * OBSERVATION_RADIUS + 1) * 102 < ten(-14)
    assert ARM / 16 > 4 * CHART_SCALE
    assert ARM / 1024 > ten(203)
    assert ARM / 800 > BINARY_SCALE
    assert 8 * ARM + ten(8) < OBSERVATION_RADIUS
    assert 3 * CENTRAL_CUT + 1 < 4 * CENTRAL_CUT < ten(8) < ARM / 16

    score_error = 100 * (101 * e + e**2 * (2 * OBSERVATION_RADIUS + 1))
    score_error += 256 * ten(7) * e + MICROSCOPIC_MISMATCH
    score_error += 5 * 1001 * positive_exp_tail(F(500000))
    assert score_error < 2 * ten(-33)
    assert 1300000 * score_error < 26 * ten(-28)

    seed_error = 1800 * CHART_SEED * BINARY_CUT**2 + 10100 * e * BINARY_CUT**2
    seed_error += 8 * BINARY_CUT * beta
    seed_error += 1000 * BINARY_CUT * positive_exp_tail(BINARY_CUT**2 / 16)
    assert seed_error < 4 * ten(-16)
    short_calibration = 100 * MICROSCOPIC_MISMATCH + 10100 * e * CENTRAL_CUT**2
    short_calibration += 8 * CENTRAL_CUT * beta
    short_calibration += 1000 * CENTRAL_CUT * positive_exp_tail(CENTRAL_CUT**2 / 16)
    short_calibration += 8192 / CENTRAL_CUT * positive_exp_tail(CENTRAL_CUT**2 / 64)
    short_calibration += F(2, 25) * ARM * beta
    assert short_calibration < 2 * ten(-31)

    # Short nested binary pieces are at depth >= r/20. Other joins use
    # r/20000 only at large scales; BINARY_SCALE is a common lower bound.
    short_tail = BINARY_CUT * positive_exp_tail(BINARY_CUT**2 / 6400)
    long_tail = BINARY_SCALE * positive_exp_tail(BINARY_SCALE**2 / (16 * 20000**2))
    assert short_tail < ten(-195) and long_tail < ten(-195)
    force_error = 2 * ten(6) * (
        101 * (100 * FAR_PATCH + 100 * FAR_PATCH**2 * ten(-20))
        + 100 * FAR_PATCH * ten(-20) + 100 * (short_tail + long_tail)
    )
    assert 6 * (4 * seed_error + 2 * short_calibration + force_error) < NORMAL_ERROR


def check_launch(e, n):
    mismatch = ten(-309)
    assert (3 * ten(133))**2 * e <= mismatch**2
    check_patches(e, mismatch)
    start = BINARY_SCALE
    lam = check_binary_fit()

    chart_support = collar_support(10 * start, 2 * CHART_SEED)
    assert chart_support < CHART_SCALE
    assert e * ten(15) * 103 * chart_support < 1
    launch_half_width = 4 * start
    launch_support = collar_support(launch_half_width, 2 * LAUNCH_SEED)
    assert 4 * launch_support < LAUNCH_RADIUS / 20
    assert LAUNCH_RADIUS >= ten(360)
    assert LAUNCH_RADIUS / ten(4) >= 100 * start
    assert e * ten(16) * launch_support < 1
    assert 2 * e * LAUNCH_RADIUS <= ten(-163)
    assert 4 * e * (8 * LAUNCH_RADIUS + 1) < ten(-14)
    assert OBSERVATION_RADIUS + ten(8) < LAUNCH_RADIUS / 4

    upper_binary_scale = max(LAUNCH_RADIUS / 10**4, FAR_PATCH / (4096 * e), NEAR_PATCH / (1024 * e))
    assert 4 * e * upper_binary_scale * 40**2 * (456 * 10**8 + 67 * 101) < lam
    assert 4 * e * upper_binary_scale * 40 * 102 <= ten(-12)
    ternary_lambda = (ten(-23) / 256)**2 / (2 * ten(20))
    assert 16 * NEAR_PATCH * (456 * 10**8 + 67 * 101) * 2053**2 < ternary_lambda
    assert 16 * NEAR_PATCH * 2053 * 102 <= ten(-12)
    assert ten(44) < (16 * ten(203))**2 * ternary_lambda**5

    force = 720 * LAUNCH_SEED * BINARY_CUT**2 + ten(5) * e * LAUNCH_RADIUS
    force += 2 * ten(27) / LAUNCH_RADIUS**3
    force += ten(-190) + 20 * e * BINARY_CUT**2 + 4 * BINARY_CUT * e
    force += 50 * BINARY_CUT * positive_exp_tail(BINARY_CUT**2 / 16)
    assert force < ten(-8) * LAUNCH_SLOPE

    # GS5 pivot and CF4 price at cutoff 80, with a rational root bound.
    root_mismatch = F(31, 10) * ten(-155)
    assert (3 * ten(133))**2 * e < root_mismatch**4
    pivot = 2 * ten(8) * root_mismatch
    assert mismatch * 320 / COARSE_DENSITY < pivot**2
    assert 16 * e < pivot
    derivative_bound = 12000 + 402 + 3000 * 80**2
    score_bound = 4 * ten(5)
    assert 4 + 40 * e < 5 * F(7, 8)
    assert 4 * 60 + 5 + 60 * 80**2 < score_bound
    assert derivative_bound < 2 * ten(7)
    variation = 4 * derivative_bound * root_mismatch * (root_mismatch + e)
    variation += 1100 * score_bound * (root_mismatch + e) + 819200 * ten(-266)
    price = (F(3, 2) * ten(5) * variation / 2) * e
    assert price < ten(-20) * e
    check_local_chart(e, price)

    # WP good-shell calibration and midpoint-weight pinning.
    h = 3 * ten(-54)
    q = ten(-166666)
    excitation = e * (pivot + e * LAUNCH_RADIUS) + price
    energy = 200 * LAUNCH_SLOPE**2 / LAUNCH_RADIUS
    energy += LAUNCH_SLOPE * (e * LAUNCH_RADIUS + LAUNCH_RADIUS**2 * q)
    local_energy = 480 * ten(5) * energy / LAUNCH_RADIUS
    root_bound = ten(-434)
    assert root_bound**2 > local_energy
    budget = root_bound + LAUNCH_RADIUS * local_energy + excitation * LAUNCH_RADIUS**2
    budget += LAUNCH_RADIUS**4 * q
    assert LAUNCH_SLOPE + budget < ten(-10)
    assert ten(12) * budget < h
    eta = e**2
    nu = 2 * e * (pivot + e * LAUNCH_RADIUS / 8)
    Q = 3 * LAUNCH_RADIUS
    assert nu * Q + eta * Q**2 < F(1, 4)
    assert (nu + eta * Q) * Q**2 < ten(-13)
    root_cut = 16 * h + 21 * LAUNCH_RADIUS * q
    radius_power_upper = F(3, 2) * ten(720)
    assert LAUNCH_RADIUS**3 < radius_power_upper**2
    root_cut += 15000 * (8 * ten(19) * e + 16 * nu) * radius_power_upper
    assert root_cut < 17 * h
    assert 1460 * ten(16) * root_cut < MICROSCOPIC_MISMATCH
    return ten(12) * budget / h


if __name__ == "__main__":
    n = 885
    e = ten(-n)
    check_binary_support()
    check_physical_chart()
    check_ternary_fit()
    check_coarse_start(e)
    check_sharp_packing(e, n)
    shell_share = check_launch(e, n)
    print(f"Area alignment and the composed near-one ledger pass at e <= 10^-{n}.")
    assert shell_share < F(3, 5)
    print("Good-shell budget / target < 3/5.")
