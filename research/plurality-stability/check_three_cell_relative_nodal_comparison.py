"""Exact scalar checks for the relative nodal comparison."""

from fractions import Fraction


def exp_partial(x, terms):
    """Return a positive Taylor lower bound on exp(x)."""
    term = total = Fraction(1)
    for index in range(1, terms):
        term *= x / index
        total += term
    return total


def main():
    smallest_variance = 1 - Fraction(23, 25) ** 2
    largest_variance = 1 - Fraction(223, 250) ** 2
    assert 1 / smallest_variance**2 < 43
    assert (1 - Fraction(23, 25)) / (1 + Fraction(23, 25)) == Fraction(1, 24)
    assert 164**2 > 43 * 26 * 24

    assert 48**2 > 43 * 26 * 2
    assert exp_partial(Fraction(28**2, 48), 48) > 164 / Fraction(139, 10**7)
    tail_norm = Fraction(14, 10**6)
    assert Fraction(139, 10**7) + Fraction(48, 10**9) < tail_norm
    available = Fraction(1, 2500) - tail_norm
    assert available / 2 == Fraction(193, 10**6)
    assert 2 * tail_norm**2 / available < Fraction(11, 10**7)

    smallest_variance = 1 - Fraction(19, 20) ** 2
    largest_variance = 1 - Fraction(22, 25) ** 2
    assert 1 / smallest_variance**2 < 121
    assert (1 - Fraction(19, 20)) / (1 + Fraction(19, 20)) == Fraction(1, 39)
    assert 440**2 > 121 * 41 * 39

    assert 100**2 > 121 * 41 * 2
    assert exp_partial(Fraction(40**2, 78), 64) > 440 / Fraction(9, 10**7)
    tail_norm = Fraction(1, 10**6)
    assert Fraction(9, 10**7) + Fraction(100, 10**9) == tail_norm
    available = Fraction(1, 2500) - tail_norm
    assert available / 2 > Fraction(199, 10**6)
    assert 2 * tail_norm**2 / available < Fraction(6, 10**9)

    assert smallest_variance > Fraction(31, 100) ** 2
    assert largest_variance < Fraction(23, 100)
    assert 2 * Fraction(22, 25) * Fraction(31, 200) / Fraction(23, 100) > Fraction(11, 10)
    assert exp_partial(Fraction(11, 20), 3) > Fraction(5, 3)
    assert 2 * Fraction(19, 20) / smallest_variance < 20
    assert Fraction(9, 130) + Fraction(1, 8) < Fraction(39, 200)
    assert 5 * Fraction(39, 200)**2 < Fraction(1, 5)
    prefactor = (
        Fraction(7, 128)
        * Fraction(31, 23)
        * Fraction(1, 3)
        * Fraction(31, 200)
        * Fraction(2, 5)
        * Fraction(4, 5)
    )
    assert prefactor > Fraction(1, 1000)
    # Bounds for the compact signed Hessian and the balance correction.
    assert Fraction(5, 3) * Fraction(22, 25) * Fraction(999, 1000) / Fraction(96, 100) > Fraction(3, 2)
    assert Fraction(3, 2) * (1 - Fraction(16, 100)) > 1
    assert 4 * (1 + Fraction(23, 200)) / Fraction(31, 100) < 15
    assert 80 / Fraction(31, 100) + 1 < 260
    assert 451 + 260 < 800
    assert Fraction(240) * Fraction(23, 100) / 27 < 3
    assert Fraction(27**2, 1) / Fraction(46, 100) > Fraction(28**2, 39)
    assert exp_partial(Fraction(28**2, 39), 64) > 2 * 10**7
    assert 13 / Fraction(2 * 10**7) + 4400 * Fraction(1, 10**18) ** 3 < Fraction(1, 10**6)
    assert (Fraction(96, 10**7) ** 2) / Fraction(2, 10**4) == Fraction(4608, 10**10)
    assert Fraction(4608, 10**10) + (800 + Fraction(1, 1000)) * Fraction(6, 10**9)**2 < Fraction(5, 10**7)
    assert Fraction(1, 2000) - Fraction(5, 10**5) - Fraction(1, 10**6) == Fraction(449, 10**6)
    assert Fraction(16, 3) < 6
    y_row_cap = 4 * (1600 + Fraction(23, 200)) / Fraction(31, 100)
    assert y_row_cap < 21000
    assert 20 * 40 * 21000 < 2 * 10**7
    assert 2 * Fraction(22, 7) * Fraction(1, 10**12) * 2 * 10**7 < Fraction(13, 10**5)
    assert Fraction(44, 10**5) > Fraction(5, 10**5) + Fraction(13, 10**5)
    assert Fraction(193, 10**6) > Fraction(3, 10**6)
    print("Exact tail, variance and relative nodal comparison constants passed.")


if __name__ == "__main__":
    main()
