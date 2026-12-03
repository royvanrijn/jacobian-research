#!/usr/bin/env python3
"""Check scalar inequalities for the explicit three-cell near-one cutoff.

The largest quantities are represented by their base-ten exponents.
"""
from fractions import Fraction


def check_bounded_chart():
    m = 100
    ell = Fraction(1, 10**3300)
    d0 = Fraction(1, 10**3400)
    alpha = Fraction(1, 10**30)
    xi = Fraction(1, 10**76)
    density_factor = Fraction(9, 10**13)
    h = 10**9
    s0 = 10**500
    b = 10 * s0
    l = 4 * b
    support_exponent = 10**1010
    q_min = Fraction(1, 10**3000)

    assert density_factor * alpha**2 > xi
    assert (1000 * (m + 2)) * ell < Fraction(1, 10**14)
    assert alpha * s0 >= 4
    assert q_min * density_factor * d0**2 > Fraction(1, 10**10000)
    assert 10 * support_exponent > 71 * 10000 + 570
    assert 4 * d0 < ell

    # MF1/MF8 use epsilon = xi / 256 and lambda = epsilon^2 / (2*10^20).
    mf_lambda = (xi / 256)**2 / (2 * 10**20)
    assert mf_lambda > Fraction(1, 10**178)
    assert (16 * s0)**2 * mf_lambda**5 > 10**44
    k = 2053
    assert ell * 16 * k * (m + 2) < Fraction(1, 10**12)
    assert ell * 16 * (456 * 10**8 + 67 * (m + 1)) * k**2 < mf_lambda

    # On a logarithmic scale this verifies the SL2 target θ_L < 10^-3300.
    assert 2 * b <= l - 1
    assert 10 * (l + 1) < 10**503
    assert support_exponent > 10**1004 + 8 + 24 + 4 * 3300
    assert l**2 < 10**1004
    assert 2 * 10**47 * Fraction(10**20, 81) < 10**68
    assert 10**68 < 10**(8 + 27 * 10000)

    sd = Fraction(1, 10**3300)
    beta_ratio = Fraction(1, 10**20)
    e_weak = Fraction(1, 10**100000)
    assert 10 * support_exponent > 100000
    assert 8 * support_exponent > 80000
    assert 9 * support_exponent > 90000
    e_times_large_cut_squared = Fraction(1, 10**79990)
    radius_term = Fraction(1, 10**89993)
    assert 20 * e_times_large_cut_squared + 4 * radius_term * beta_ratio < sd
    assert 5 * 1001 * Fraction(1, 10**166666) < sd
    assert 100 * (e_weak * (1 + m) + radius_term * e_weak) + 10**10 * e_weak < sd
    assert 1300000 * 3 * sd < Fraction(1, 10**260)

    # Dyadic tail: exp(-r^2/(16*20000^2)) <= 10^13000 * r^-2000.
    assert 1000 * 16 * 20000**2 < 10**13
    tail_at_h = Fraction(10**13000, h**1999)
    assert tail_at_h == Fraction(1, 10**4991)
    assert Fraction(1, 10240) - (2 + Fraction(1, 1024)) * alpha > Fraction(1, 20000)
    assert Fraction(1, 10) - 4 * alpha > Fraction(1, 20)
    assert 2000 * (100 * ell * (1 + beta_ratio) + 100 * ell**2 * beta_ratio
                   + 100 * tail_at_h) < Fraction(1, 10**3293)
    # Bound exp(-H^2/16) by the same summable weaker tail.
    assert 40 * 18 * sd * h**2 + 20 * e_weak * h**2 + 4*h*beta_ratio*e_weak + 50*tail_at_h < Fraction(1, 10**3278)
    assert Fraction(2, 10**3278) + Fraction(1, 10**3297) + Fraction(1, 10**3293) < Fraction(1, 10**3270)
    assert Fraction(2, 10**3270) / q_min < Fraction(1, 10**260)

    # The crossing segment supplies oriented alignment and gauge slack.
    target_normal_error = Fraction(1, 10**22)
    assert ell * target_normal_error / (2 * 10**5) > d0
    assert target_normal_error / 2 > Fraction(1, 10**260)
    assert target_normal_error + Fraction(1, 10**260) < Fraction(1, 10**21)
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
    sqrt_energy = Fraction(15, 10**20) + Fraction(2, 10**15)
    energy = Fraction(200, 10**40) + Fraction(2, 10**50)
    remaining = Fraction(2, 10**30)
    assert sqrt_energy + energy + remaining < Fraction(3, 10**15)
    assert Fraction(1, 10**20) + sqrt_energy + energy + remaining < bound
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
    initial_fit = Fraction(40 * 18, 10**14)
    initial_tail = Fraction(50 * 512, 10**24)
    chain_tail = Fraction(2 * 10**11, 10**27)
    last_tail = Fraction(2 * 10**27, 10**36)
    assert initial_fit + initial_tail + chain_tail + last_tail + Fraction(1, 10**20) < Fraction(1, 10**8)
    print("Central replacement and annular collar scalar budgets pass.")


def check_composed_cutoff():
    chart_power = 10**1010
    observation_power = chart_power + 6
    target_area_power = 3300
    # log10 h >= -(3300+5+2(log10 b+1)).
    width_power_upper = target_area_power + 5 + 2 * (observation_power + 1)
    slope_power_upper = width_power_upper + 20
    arm_onset_power_upper = 240 + 10 * slope_power_upper
    log_radius_power_upper = 5 + 2 * arm_onset_power_upper + 1
    q_power = 40 * chart_power + 67300
    assert log_radius_power_upper + 2 < q_power
    assert 10 * chart_power > 71 * 10000 + 570

    # R_a >= S_a = 10^240 Λ^-10 and h = 10^20 Λ <= 1.
    # In each check the power of Λ^-1 on the left dominates the right.
    assert 9 * 240 > 55 + 2 * 30 + 1 and 9 * 10 >= 4  # CB3 ceiling
    assert 8 * 240 >= 35 and 8 * 10 >= 1  # CB3 noise
    assert 240 + 20 >= 17 and 10 >= 1  # NC2 radius
    assert 8 * 240 + 2 * 20 >= 30 and 8 * 10 >= 2  # NC2 noise
    # R_a >= 10^17/h; compare against the requirements of AG19.
    assert 3 * 17 > 4 and 3 >= 1
    assert 7 * 17 > 25 + 2 and 7 >= 1
    assert 10**17 * 10**5 > 8  # 10^17/h >= 8b for b >= 1, m_* <= 1.
    print("The explicit correlation bound satisfies all composed cutoff inequalities.")


if __name__ == "__main__":
    check_bounded_chart()
    check_annular_fit()
    check_central_fit()
    check_composed_cutoff()
