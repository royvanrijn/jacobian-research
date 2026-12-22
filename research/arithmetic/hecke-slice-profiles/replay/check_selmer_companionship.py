"""Finite checks for the depth and the first differing marked Selmer spaces.

Python 3.12. The probability bounds use only rational arithmetic.
The optional --symbols replay uses the original PARI/GP 2.15.4 calculation.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from math import comb, prod


def inertia(d):
    assert d >= 2
    return 5 if d == 2 else d + 2


def mutual(c, plus, minus):
    return min(c, 1 + inertia(plus), 1 + inertia(minus))


def valuation(x):
    assert x
    return (x & -x).bit_length() - 1


def depth_checks():
    # q, a_q, d_+, d_-, depth, good T_19 residues modulo 256
    for q, a, i, j, h, traces in [(13, -2, 4, 2, 2, (183, 211)),
                                  (31, 4, 2, 2, 6, (163, 227))]:
        # Count on y^2 + (x+1)y = x^3 - x^2 - 9x - 8.
        assert a == -sum((disc > 0) - 2*(disc == q-1)
                         for x in range(q)
                         for disc in [pow((x+1)**2+4*(x**3-x*x-9*x-8), (q-1)//2, q)])
        assert [valuation(q + 1 - a), valuation(-q - 1 - a)] == [i, j]
        assert mutual(valuation(2*(q+1)), i, j) == valuation(traces[0]-traces[1]) == h
    # Conditional tail on the selected ray classes. Replace 0 by 2^k
    # so the valuation is defined and agrees up to the tested cutoff.
    for s in range(2, 12):
        modulus = 2 ** (s - 2)
        count = sum(mutual(2 + valuation(u), 2 + valuation(v),
                           2 + valuation(v + u)) >= s
                    for u in range(1, modulus + 1)
                    for v in range(1, modulus + 1))
        assert F(count, modulus**2) == F(1, modulus * 2**(0 if s <= 6 else s-5))


@cache
def radical_count(n, k):
    """Choose a k-plane, then a nonsingular alternating form on the quotient."""
    if k < 0 or k > n or (n-k) % 2:
        return 0, 0
    planes = prod(F(2**n-2**i, 2**k-2**i) for i in range(k))
    m = n-k
    nonsingular = 2**comb(m, 2)*prod(1-F(1, 2**i) for i in range(1, m, 2))
    assert int(planes) == planes and int(nonsingular) == nonsingular
    return int(planes), int(nonsingular)


@cache
def law(n):
    if n == 0:
        return (F(1),)
    # Append a uniform last column, then the matching row. If the
    # column kills the old radical the nullity grows by one.
    row = [F(0)]*(n+1)
    for k, p in enumerate(law(n-1)):
        row[k+1] += p / 2**k
        if k:
            row[k-1] += p * (1-F(1, 2**k))
    for k, p in enumerate(row):
        planes, count = radical_count(n, k)
        assert p * 2**comb(n, 2) == planes * count
    return tuple(row)


def separate(n, marked=True):
    # Every k-plane has equal mass under GL_n.
    return 1 - sum(p*p/(radical_count(n, k)[0] if marked else 1)
                   for k, p in enumerate(law(n)) if p)


def weight(n):
    return F(1, 2**comb(n, 2)) / prod(1-F(1, 2**i) for i in range(1, n+1))


def bounds(parity, depth, marked):
    # Normalise the limit distribution separately on each parity.
    # The ratio w(n+1)/w(n) = 2/(2^(n+1)-1) bounds the tail.
    ns = list(range(parity, 16, 2))
    mass = [weight(n) if n in ns else F(0) for n in range(16)]
    total = sum(mass)
    tail = 2*weight(ns[-1]+2)
    for _ in range(depth-2):
        mass = [sum(w*law(n)[k] for n, w in enumerate(mass) if k <= n)
                for k in range(len(mass))]
    assert sum(mass) == total
    numerator = sum(w*separate(n, marked) for n, w in enumerate(mass))
    return numerator/(total+tail), (numerator+tail)/(total+tail)


def checks():
    depth_checks()
    assert separate(2) == F(1, 2)
    assert separate(3) == F(7, 8) and separate(3, False) == F(7, 32)
    assert law(2)[2]**4 * separate(2) == F(1, 32)
    for marked in (True, False):
        thresholds = [bounds(b, 6, marked) for b in (0, 1)]
        thresholds.append(tuple((a+b)/2 for a, b in zip(*thresholds)))
        for event, (lo, hi) in zip(('positive', 'negative', 'all'), thresholds):
            scale = 10**10
            floor = int(lo*scale)
            assert floor < lo*scale <= hi*scale < floor+1
            print('marked' if marked else 'dimension', event, floor, floor+1, '/ 10^10')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser()
    parser.add_argument('--symbols', action='store_true')
    if parser.parse_args().symbols:
        from check_431_signs import check_depths
        check_depths()
    checks()
