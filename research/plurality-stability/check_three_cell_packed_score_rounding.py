#!/usr/bin/env python3
"""Replay the scalar guards in (PSR1)–(PSR2) with exact rationals."""

from fractions import Fraction


def ten(power):
    return Fraction(10) ** power


def main():
    n = 1200
    k = 2053
    a = Fraction(1, 100)
    xi = ten(-17)
    seed = ten(174)
    exponent = ten(-n)
    scale = ten(-86) / (10 * (n + 1) + 4)
    epsilon = xi / 256
    lam = epsilon**2 / (2 * ten(20))

    # UR6, MF1, MF8 and JD1.
    assert n >= 71 * 8 + 570
    assert lam > ten(-60)
    assert (16 * seed) ** 2 * lam**5 >= ten(44)
    assert (46 * ten(9) / 4 + 67) * 16 * k**2 * ten(-86) < ten(-67)
    assert 16 * k * ten(-86) < ten(-12)
    assert exponent * (10 * (n + 1) + 4) <= ten(-33)
    assert a * seed >= 4
    assert a * ten(-86) <= ten(-14)
    assert 9 * ten(-13) * a**2 > xi
    assert 8 * a < 1

    # Uniform packing, using log(10)<3 for both Gaussian tails.
    assert (4 * (n + 1))**2 >= 24 * (n + 1)
    assert (10 * (n + 1))**2 >= 18 * (n + 1)
    assert max(seed, 4 * (n + 1) / a) <= ten(175) * (n + 1)
    assert exponent * ten(175) * (n + 1) <= scale
    assert 4 * 11**2 * 14**2 * ten(2 * 175 + 2 * 86) < ten(527)
    assert Fraction(n + 2, n + 1) ** 12 < 10
    assert 40 * ten(527) + 60 < ten(530)
    assert (ten(530) * (n + 1)**6) ** 2 <= ten(n)

    # Rounding and the normalized square repair.
    lipschitz = Fraction(6, 5)
    assert Fraction(22, 7)**2 < 8 * lipschitz**2
    assert Fraction(1, 2) - lipschitz / 6 == Fraction(3, 10)
    assert Fraction(3, 10) - lipschitz * exponent**4 > Fraction(1, 4)
    assert 8 * exponent**4 <= 1
    assert 2 * (2 * exponent**2 + lipschitz) < 10
    assert 4 * lipschitz < 5
    assert 60 * exponent < Fraction(1, 2)
    assert (118 - 120 * ten(-n // 2)) ** 2 > 34**2 * 10
    assert 24 * ten(-4) < Fraction(1, 20)**2
    assert 24 * Fraction(205, 100)**2 < 2 * 8**2
    assert 2 / Fraction(95, 100)**2 < 3
    assert 3**2 * 8**2 * 2 < 36**2
    assert Fraction(1, 600 * 100**2) > ten(-7)
    assert 120 * ten(7) < (10**5 - 1)**2
    assert 20**4 * exponent**3 < 1
    assert 5 - Fraction(5552, 4) == -1383
    print("PSR1–PSR3: explicit localization and entrance guards verified")


if __name__ == "__main__":
    main()
