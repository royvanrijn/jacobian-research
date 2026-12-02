#!/usr/bin/env python3
"""Check scalar slack in MF1–MF8 with exact rational arithmetic."""

from fractions import Fraction


def main():
    radius = 2053
    pi_upper = Fraction(22, 7)
    gaussian_c0_lower = Fraction(79, 100)
    gaussian_c0_upper = Fraction(4, 5)
    lambda_max = Fraction(1, 2 * 10**20)
    width_ratio = lambda_max / 10**8
    smoothing_ratio = Fraction(1, 10**11)

    # w/lambda and t/lambda are increasing in lambda.
    assert 4000 * pi_upper * 2049**2 * lambda_max < 10**11
    assert 1000 * (2049 + 2) < 3 * 10**6
    assert 150 + 34 == 184 and 184 * 5 < 1000
    assert Fraction(4, 3) * pi_upper * 2050 + 2 * lambda_max / gaussian_c0_lower < 9000
    assert 6015000 * smoothing_ratio + 180 * width_ratio < Fraction(1, 1000)

    first_sweep = (
        Fraction(4, 3) * pi_upper * 2049 + 2 * lambda_max / gaussian_c0_lower
    ) / 1920
    assert first_sweep + Fraction(1, 1000) < Fraction(49, 10)
    assert Fraction(49, 10) < 5 * Fraction(99, 100)
    inner_perimeter_factor = Fraction(385, 100)
    second_sweep = (
        inner_perimeter_factor * 128 + 100 * lambda_max
    ) / (128 - 2 - 2 * lambda_max)
    assert second_sweep + Fraction(1, 1000) < Fraction(395, 100)
    assert Fraction(395, 100) < 4 * Fraction(99, 100)
    # First filling and subsequent smoothing budget.
    assert 2 * Fraction(3, 2) * 21 + 2 < 70
    assert 8 * width_ratio + 71 / gaussian_c0_lower < 100
    # 1536 pi K^2 delta^7 / (w^8 lambda) and the model collar error.
    assert 1536 * pi_upper * radius**2 / 10**90 < 1
    assert 48**2 * radius < 10**8
    assert 4 * Fraction(3, 2) * 22 + 2 < 200
    assert 200 * 8 * 10**6 * 4100**3 < 2 * 10**20
    assert 4 * 200 * 20000 * radius**3 < 2 * 10**20

    # Weighted repair and the two flattening errors.
    assert Fraction("1.45e10") * pi_upper + Fraction("1.5e23") * pi_upper**2 / (
        4 * 10**24
    ) < Fraction("4.56e10")
    assert 16 + 16 * pi_upper < 67
    chi_max = Fraction(2, 10**12)
    fill_coefficient = (1 + chi_max) * gaussian_c0_upper * Fraction(4, 3) * pi_upper
    repair_coefficient = Fraction("4.56e10") / (2 * 10**12)
    flatten_coefficient = 16 * pi_upper / 10**12
    assert fill_coefficient + repair_coefficient + flatten_coefficient < 4 * (1 - chi_max)

    target = Fraction(1, 100)
    lam = target**2 / (2 * 10**20)
    length_squared = lam**5 / 10**44
    ell = Fraction("1e-42")
    e = Fraction("1e-125")
    assert lam == Fraction("5e-25") and length_squared >= Fraction("1e-83")**2
    assert (Fraction("4.56e10") + 67 * 2) * radius**2 * ell <= lam
    assert (e / ell)**2 <= length_squared and e * 3 <= Fraction("1e-33")
    assert radius * ell * 3 <= Fraction("1e-12")
    print("MF1–MF8 scalar bounds verified. At target 1/100: eta <= 5e-25, delta <= 1e-83.")


if __name__ == "__main__":
    main()
