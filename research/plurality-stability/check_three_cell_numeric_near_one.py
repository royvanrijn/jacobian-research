#!/usr/bin/env python3
"""Check scalar inequalities for the explicit three-cell near-one cutoff.

The largest quantities are represented by their base-ten exponents.
"""
from fractions import Fraction


def check_bounded_chart():
    m = 100
    ell = Fraction(1, 10**120)
    d0 = Fraction(1, 10**200)
    alpha = Fraction(1, 10**7)
    xi = Fraction(1, 10**30)
    density_factor = Fraction(9, 10**13)
    h = 10**9
    s0 = 10**250
    b = 10 * s0
    support_exponent = 2200
    density_floor = Fraction(1, 10**3000)

    assert density_factor * alpha**2 > xi
    assert (1000 * (m + 2)) * ell < Fraction(1, 10**14)
    assert alpha * s0 >= 4
    assert density_floor * density_factor * d0**2 > Fraction(1, 10**4000)
    assert 4 * d0 < ell

    # MF1/MF8 use epsilon = xi / 256 and lambda = epsilon^2 / (2*10^20).
    mf_lambda = (xi / 256)**2 / (2 * 10**20)
    assert mf_lambda > Fraction(1, 10**86)
    assert (16 * s0)**2 * mf_lambda**5 > 10**44
    k = 2053
    assert ell * 16 * k * (m + 2) < Fraction(1, 10**12)
    assert ell * 16 * (456 * 10**8 + 67 * (m + 1)) * k**2 < mf_lambda

    # BP1 uses T_b < 10^254 and slope 2 * 10^-120.
    assert 100 * (b + 1) < 10**254
    assert 650 + 4 * 254 + 4 * 120 == 2146 < support_exponent
    assert 10 * support_exponent >= 2146 + 18

    sd = Fraction(1, 10**120)
    beta_ratio = Fraction(1, 10**20)
    assert 10 * support_exponent > 10000
    assert 8 * support_exponent - 10 > 17000
    assert 9 * support_exponent - 5 > 19000
    e_weak = Fraction(1, 10**10000)
    e_times_large_cut_squared = Fraction(1, 10**17000)
    radius_term = Fraction(1, 10**19000)
    central_calibration = 100 * sd + 100 * (m + 1) * e_times_large_cut_squared
    central_calibration += 8 * radius_term * beta_ratio + Fraction(1, 10**200)
    assert central_calibration < Fraction(1, 10**116)
    assert 5 * 1001 * Fraction(1, 10**166666) < sd
    assert 100 * (e_weak * (1 + m) + radius_term * e_weak) + 10**10 * e_weak < sd
    assert 1300000 * 3 * sd < Fraction(1, 10**90)

    # RF1 relative force on each chain and RF2 relative calibration.
    assert 2 * 21760 * 9 + 12 * Fraction(22, 7) * 9**2 + 32 * (128 + 4) < 10**6
    assert 512 * Fraction(4, 7) + 2048 / Fraction(4) < 1000
    assert (2 * m + 1) * 4 * ell < Fraction(1, 10)
    assert Fraction(79, 200) > Fraction(1, 3)

    # Dyadic tail: exp(-r^2/(16*20000^2)) <= 10^13000 * r^-2000.
    assert 1000 * 16 * 20000**2 < 10**13
    tail_at_h = Fraction(10**13000, h**1999)
    assert tail_at_h == Fraction(1, 10**4991)
    assert Fraction(1, 10240) - (2 + Fraction(1, 1024)) * alpha > Fraction(1, 20000)
    assert Fraction(1, 10) - 4 * alpha > Fraction(1, 20)
    normalized_force_error = 2 * 10**6 * (
        (m + 1) * (100 * ell + 100 * ell**2 * beta_ratio) +
        100 * ell * beta_ratio + 100 * tail_at_h
    )
    assert normalized_force_error < Fraction(1, 10**108)
    seed_error = 100 * 18 * sd * h**2 + 100 * (m + 1) * e_weak * h**2
    seed_error += 8 * h * beta_ratio * e_weak + 1000 * tail_at_h
    assert seed_error < Fraction(1, 10**97)
    assert 4 * seed_error + 2 * central_calibration + normalized_force_error < Fraction(1, 10**95)
    assert Fraction(6, 10**95) < Fraction(1, 10**90)

    # The crossing segment supplies oriented alignment and gauge slack.
    target_normal_error = Fraction(1, 10**22)
    assert ell * target_normal_error / (2 * 10**5) > d0
    assert target_normal_error / 2 > Fraction(1, 10**90)
    assert target_normal_error + Fraction(1, 10**90) < Fraction(1, 10**21)
    assert d0 + ell / 10**5 < ell / 10**4
    delta0 = Fraction(3, 10**21)
    assert 2 * d0 < delta0
    assert 2 * delta0 < Fraction(1, 1000)
    assert 4 * delta0 + Fraction(8, 45) * (4 * 19 * delta0 + 2*d0) < 30 * delta0
    assert 4 * 55 * delta0 + 2 * d0 < Fraction(1, 10**17)
    assert 30 * delta0 < Fraction(2, 10**17)
    print("Scalar margins of the numerical bounded-chart transfer pass.")


def check_annular_fit():
    bound = Fraction(1, 10**10)
    radius_floor = 10**7
    force_floor = Fraction(1, 200)
    sqrt_energy_coeff = 10**5
    noise_flux_coeff = 2000
    tail_flux_coeff = 100
    flux_difference = (
        sqrt_energy_coeff + Fraction(noise_flux_coeff + tail_flux_coeff, radius_floor) + 1
    ) * bound
    assert flux_difference < force_floor / 100
    moment_difference_per_radius = (
        Fraction(10**6, radius_floor)
        + Fraction(5000, radius_floor**3)
        + Fraction(100, radius_floor)
    ) * bound
    assert moment_difference_per_radius < force_floor / 100
    assert 2 * Fraction(10, 7) * (
        Fraction(1, 100) + Fraction(3, 10**6) + Fraction(2, 100)
    ) < Fraction(1, 8)
    angle_err = (3 * 26000 + 3 * 10**4 + 10**3) * bound / force_floor
    assert angle_err < Fraction(1, 300)

    # Final width components: sqrt(E), R E, e R^2 + R^4 tail.
    width_root_energy = 400 * 10**6
    width_energy = 13 * 3 * 26000 / force_floor
    width_forcing_and_tail = (
        400 * (5000 + 100 + 4 * 10**3 + 2 * 10**4 + Fraction(10**3, 8))
        + 13 * (3 * 10**4 + 10**3) / force_floor
    )
    assert max(width_root_energy, width_energy, width_forcing_and_tail) < 10**10

    # NC2 implies R^4 tail <= h^2/10^30 for every h in (0,1].
    assert Fraction(120 * (2 * 10**12)**5, (10**17)**6) < Fraction(1, 10**30)
    # Budgets below are divided by h and use h <= 1.
    sqrt_energy = Fraction(15, 10**19) + Fraction(2, 10**15)
    energy = Fraction(200, 10**22) + Fraction(2, 10**30)
    remaining = Fraction(2, 10**30)
    assert sqrt_energy + energy + remaining < Fraction(4, 10**15)
    assert Fraction(1, 10**11) + sqrt_energy + energy + remaining < bound
    print("NC1–NC3 scalar implications verified")

def check_central_fit():
    # AG17–AG19: the displayed coefficients after division by m_*.
    strip_cost = Fraction(1460 * 4, 10**5)
    tail_cost = Fraction(1460 * 8 * 512, 10**9)
    repair_cost = Fraction(1460 * 8000 * 3 * 10**19, 10**30)
    assert strip_cost == Fraction("0.0584")
    assert tail_cost < Fraction("0.006")
    assert repair_cost < Fraction("0.001")
    assert strip_cost + tail_cost + repair_cost < 1

    # Dyadic and last-join tails in CB3–CB4.
    dyadic_tail = 2000 * 2 * (16 * 20**2)**2 * Fraction(8, 7)
    last_tail_constant = 2000 * 2 * (16 * (2 * 10**5)**2)**2
    assert dyadic_tail < 2 * 10**11
    assert last_tail_constant < 2 * 10**27
    # Binary seed and chain force errors divided by Λ, using H = 10^8/Λ
    # and R >= 10^12/Λ for the last tail.
    initial_fit = Fraction(40 * 18, 10**14)  # θ = 10^-30 Λ^3, H = 10^8/Λ.
    initial_tail = Fraction(50 * 512, 10**24)
    chain_tail = Fraction(2 * 10**11, 10**27)
    last_tail = Fraction(2 * 10**27, 10**36)
    assert initial_fit + initial_tail + chain_tail + last_tail + Fraction(1, 10**20) < Fraction(1, 10**8)
    print("Central replacement and annular collar scalar budgets pass.")


def check_polynomial_collar():
    # SL2 uses a fixed observation radius L=21.
    assert 2 * 10 <= 21 - 1
    assert Fraction(8 * 4 * 65536, 81) * 10**(441 + 20 + 68) < 10**600
    assert 2 * 10**600 * 10**16 < 10**650  # theta^4 slack in BP3.

    # One-dimensional crossing width, divided by T_b.
    c0_lower, c0_upper = Fraction(79, 100), Fraction(4, 5)
    assert Fraction("0.73") < c0_lower * Fraction(99, 100) - Fraction("0.05")
    assert Fraction("2.628") == Fraction("3.6") * Fraction("0.73")
    pi_upper = Fraction(22, 7)
    assert pi_upper * c0_upper + pi_upper * 8 / 200**3 + 3 * pi_upper / 10**6 < Fraction("2.52")
    print("Fixed-window normal and two-branch cut margins pass.")


def check_composed_cutoff():
    chart_power = 2200
    observation_power = chart_power + 6
    target_area_power = 120
    # h >= 10^(-3300-5-2(log10 b+1)).
    width_power_upper = target_area_power + 5 + 2 * (observation_power + 1)
    slope_power = 2281
    assert 2 * slope_power >= width_power_upper + 22
    purity_power = 30 + 2 * slope_power
    arm_onset_power = 90 + 5 * purity_power
    assert arm_onset_power == 23050
    support_power_upper = 650 + 4 * (3 + arm_onset_power) + 4 * (30 + 3 * slope_power)
    assert support_power_upper == 120354

    radius_power = 123000
    noise_power = 375000
    assert radius_power >= support_power_upper + 6
    assert noise_power >= support_power_upper + 16
    assert noise_power > 71 * 4000 + 570
    assert noise_power >= 10 * chart_power
    assert noise_power - radius_power > 55 + 2 * purity_power + 1
    assert noise_power - 2 * radius_power >= 35 + slope_power
    assert radius_power >= 17 + width_power_upper
    assert noise_power - 2 * radius_power > 30 + 2 * width_power_upper
    assert radius_power > 1 + observation_power
    assert 3 * radius_power >= 4 + width_power_upper
    assert noise_power - 3 * radius_power > 27 + width_power_upper
    print(f"All cutoff budgets pass at 1-rho <= (1/2) * 10^-{2 * noise_power}.")


if __name__ == "__main__":
    check_polynomial_collar()
    check_bounded_chart()
    check_annular_fit()
    check_central_fit()
    check_composed_cutoff()
