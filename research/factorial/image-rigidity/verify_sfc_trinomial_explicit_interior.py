"""Check the algebra and constants for the explicit trinomial interior bound."""

from fractions import Fraction

import sympy as sp


def check_remainder():
    a, b, c, d, e, f, g, distance = sp.symbols("a b c d e f g distance")
    first = a
    cross = 2 * (a + distance * b)
    last = a + 2 * distance * b + distance**2 * c
    mixed_cubic = 3 * (d + 2 * distance * e + distance**2 * f)
    last_cubic = d + 3 * distance * e + 3 * distance**2 * f + distance**3 * g
    remainder = last**2 * d + first * cross * last_cubic - first * last * mixed_cubic
    divided = (
        3 * a**2 * f - 6 * a * b * e - a * c * d + 4 * b**2 * d
        + distance * (2 * a**2 * g - 6 * a * c * e + 4 * b * c * d)
        + distance**2 * (2 * a * b * g - 3 * a * c * f + c**2 * d)
    )
    assert sp.expand(remainder - distance**2 * divided) == 0


def check_gram():
    x, y, z = sp.symbols("x y z")
    gram = sp.Matrix([[1, x, x * y * z], [x, 1, y], [x * y * z, y, 1]])
    assert sp.expand(gram.det() - ((1 - x**2) * (1 - y**2) - (x * y) ** 2 * (1 - z) ** 2)) == 0


def check_bounds():
    pure_cap = 3500
    pair_weight = 16 * 13
    entry_cap = 10**12
    mixed_cap = 4 * 10**8
    angular_limit = 32
    assert 8 * pure_cap * pair_weight**3 < entry_cap
    assert pure_cap * 21 * 16**3 < mixed_cap
    assert (14**2 + 4) <= 16**2
    assert (14**3 + 3 * 14 * 4 + 6) <= 16**3
    assert 152 * 10**30 * mixed_cap * 33**5 * Fraction(3, 8) ** (angular_limit**2 // 8) < 1

    gaussian_eigenvalue = min(Fraction(1, 64 * 8), Fraction(2, 112 * 9), Fraction(16, 256 * 11))
    epsilon = Fraction(12, 10**9)
    assert gaussian_eigenvalue == Fraction(1, 512)
    assert 8 * epsilon < gaussian_eigenvalue / 100
    assert 99 * gaussian_eigenvalue / 100 >= Fraction(1, 520)
    assert Fraction(3, 4) ** 2 * Fraction(100, 101 * 20) ** 3 > Fraction(1, 150) ** 2
    assert 8**2 * 1040**3 * epsilon**2 < Fraction(1, 300) ** 2

    h_root = 10**15
    quadratic_squared = Fraction(93 * 1058, 2) ** 2 * 2
    third_order = Fraction(4 * 47**3, 3)
    assert quadratic_squared < (211000 - third_order) ** 2
    assert 6 * 211000 < 1270000
    assert 1270000 + 4 * 94 + Fraction(112, h_root) < 1400000
    assert Fraction(1, 1) / (1 - Fraction(1400000, h_root)) < Fraction(15, 14)
    assert Fraction(1400000 * 8, h_root) * Fraction(15, 14) == epsilon


def main():
    check_remainder()
    check_gram()
    check_bounds()
    print("Verified the explicit interior identities and constants at cutoff 2*10^30.")


if __name__ == "__main__":
    main()
