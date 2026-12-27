"""Exact controls for the absolute 431 theta formula. Run with sage -python."""

from fractions import Fraction as Q
from math import isqrt

from sage.all import ZZ, matrix, pari
from check_prime_spin import forms


def traces(limit):
    # Enumerate on the minimal model of the twist by -3, including infinity.
    a = [0] * (limit + 1)
    a[1] = 1
    for p in range(2, limit + 1):
        if any(p % j == 0 for j in range(2, isqrt(p) + 1)):
            continue
        if p == 3:  # additive
            continue
        points = sum((y*y + x*y - x**3 + x*x + 78*x - 287) % p == 0
                     for x in range(p) for y in range(p))
        a[p] = p - points
    for n in range(2, limit + 1):
        p = next(j for j in range(2, n + 1) if n % j == 0)
        if p < n:
            m = n // p
            a[n] = a[m] * a[p] - (p * a[m//p] if m % p == 0 and p != 3 else 0)
    return a


def bound():
    # 0.1 < 2*pi/sqrt(3879) < 0.103 by 3.14 < pi < 22/7.
    assert Q(1, 10)**2 * 3879 < (2*Q(314, 100))**2
    assert (2*Q(22, 7))**2 < Q(103, 1000)**2 * 3879
    lo, hi = Q(90, 100), Q(91, 100)
    t = Q(103, 1000)
    assert 1-t+t*t/2-t**3/6 > lo and 1-Q(1, 10)+Q(1, 200) < hi
    a = traces(45)
    assert a[1:9] == [1, 1, 0, -1, 3, 0, 2, -3]
    assert list(pari.ellinit([1, -1, 0, -78, 287]).ellan(45)) == a[1:]
    upper = 2 * sum(Q(c, n) * (hi if c > 0 else lo)**n
                    for n, c in enumerate(a[1:], 1)) + 4*hi**46/(1-hi)
    assert upper < Q(382, 100)
    print("45 terms and absolute tail: L < 3.82")


def theta():
    # Reconstruct each Gram matrix from its three minors. Count both signs
    # directly, independently of the completed-square C++ enumerator.
    targets = {3: 1, 15: 1, 23: -1, 55: -1, 119: -2, 17447: 0}
    totals = dict.fromkeys(targets, 0)
    for weight, a, b, c, A, B, C in forms():
        d, e, f = [(431*u + v) / a for u, v in [(A, b*b), (B, b*c), (C, c*c)]]
        G = matrix(ZZ, [[a, b, c], [b, d, e], [c, e, f]])
        assert G.det() == 4*431**2 and G.is_positive_definite()
        for n in targets:
            count = pari(G).qfminim(n, 0)[0] - pari(G).qfminim(n-1, 0)[0]
            assert count % 2 == 0
            totals[n] += weight * (ZZ(count) // 2)
    assert totals == targets
    print("C(n) by direct norm counts:", totals)


if __name__ == "__main__":
    bound()
    theta()
