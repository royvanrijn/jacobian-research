"""Exact bounds used in the fixed-boundary, four-mask argument at p=257.

CPython 3, standard library only.  The 366,145 sorted frequency triples
include the all-zero triple.  No floating point arithmetic is used.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial

P = 257
FREE = 97
LIVE = 145
SCALE = 1 << 30
PRECISION = 1 << 58


def cosine_interval(j):
    """Enclose SCALE*cos(2*pi*j/P) for 0 <= j <= 128."""
    # 3.14159 < pi < 3.14160. The angles lie in [0,pi].
    lo = Fraction(2 * 314159 * j, 100000 * P)
    hi = Fraction(2 * 314160 * j, 100000 * P)
    lower = sum((-1)**i * hi**(2*i) / factorial(2*i) for i in range(10))
    upper = sum((-1)**i * lo**(2*i) / factorial(2*i) for i in range(11))
    return max(-SCALE, int(lower * SCALE // 1)), min(SCALE, -int(-upper * SCALE // 1))


def ceil_div(a, b):
    return -(-a // b)


def mass_bounds():
    intervals = [cosine_interval(j) for j in range(129)]
    units = [factorial(i) % P for i in range(P)]
    table = []
    for frequency in range(129):
        row = [intervals[min(x, P-x)] for x in (frequency*w % P for w in units)]
        table.append(tuple(zip(*row)))

    # Scale each triple factor by 3*SCALE. Capping the interval endpoints
    # at +/- SCALE is useful in frequencies with two zero entries.
    den = (3*SCALE)**FREE
    mean_den = den * LIVE**FREE
    arbitrary = selected = count = 0
    for a, b, c in combinations_with_replacement(range(129), 3):
        if not c:
            continue
        multiplicity = (1 if a == c else 3 if a == b or b == c else 6)
        multiplicity *= 1 << ((a > 0) + (b > 0) + 1)
        count += multiplicity
        a0, a1 = table[a]
        b0, b1 = table[b]
        c0, c1 = table[c]
        factors = [max(-(x+y+z), u+v+w)
                   for x, y, z, u, v, w in zip(a0, b0, c0, a1, b1, c1)]
        factors.sort(reverse=True)
        product = 1
        for x in factors[:FREE]:
            product *= x
        arbitrary += multiplicity * ceil_div(PRECISION * product, den)
        selected += multiplicity * ceil_div(PRECISION * sum(factors[:LIVE])**FREE,
                                             mean_den)
    assert count == P**3 - 1
    print("Nonzero frequencies", count)
    print("Nonconstant mass, arbitrary free sites", arbitrary, "/", PRECISION)
    print("Nonconstant mass, selected free sites", selected, "/", PRECISION)
    assert 4*arbitrary < 17*PRECISION
    assert 10000*selected < 56*PRECISION


def constants():
    # Bound on the exponent of 257 in the four-mask test.
    assert 6**1000 < 2**2585 and 10**1000 < P**415
    rho = Fraction(503, 5000)
    # Orientation losses and the size of the shared forbidden set.
    assert (Fraction(20, 21)**10 * Fraction(7, 6)**3)**1100 < Fraction(1, 2**40)
    assert (Fraction(19, 18)**100 * Fraction(6, 7)**37)**110 < Fraction(1, 2**40)
    assert 63*12416 > 100*(7801+22-1) and 7801*1415 > 11038*1000
    assert 2**(3725-20) > 2**2680 * P**128
    assert P**100 < 2**801
    assert Fraction(3, 10) - Fraction(801, 34*256) - Fraction(20, 11000) > Fraction(1, 5)
    margin = Fraction(1, 256) - Fraction(1, 2**19)
    # Even perfect uniformity cannot make the rounded test certify.
    sharp = Fraction(10056, 100000)
    error = Fraction(1, 2**19)
    assert error + (rho/sharp)**64 * (Fraction(1, P)-error) > Fraction(1, 256)
    margin -= Fraction(1, 2**14)
    assert margin**2 > 2**400 * 256 * rho**128
    assert margin**2 > 2**94 * 256 * Fraction(21, 40)**128


if __name__ == "__main__":
    constants()
    mass_bounds()
