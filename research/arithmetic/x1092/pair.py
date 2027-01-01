"""Rational intersections of two smooth conics by homogeneous elimination."""

import sys
from collections import Counter
from itertools import combinations
from math import gcd

from sage.all import QQ, ZZ, PolynomialRing

A = PolynomialRing(ZZ, "t")
t = A.gen()


def canon(x, y, z):
    g = gcd(x, y, z)
    if (z or y or x) < 0:
        g = -g
    return (x // g, y // g, z // g)


def prep(q):
    a, b, c, d, e, f = q
    return a, b * t + c, d * t**2 + e * t + f


def intersect(u, v):
    a, b, c = u
    d, e, f = v
    k = a * e - d * b
    h = a * f - d * c
    R = a * h * h - b * h * k + c * k * k
    assert R
    for fac, p in R.factor():
        if fac.degree() == 1:
            m, n = -int(fac[0]), int(fac[1])
            kk = int(k[1]) * m + int(k[0]) * n
            hh = int(h[2]) * m * m + int(h[1]) * m * n + int(h[0]) * n * n
            if kk:
                yield canon(-hh, m * kk, n * kk)
            elif not hh:
                for root, _ in (
                    a * t**2
                    + (b[1] * m + b[0] * n) * t
                    + c[2] * m * m
                    + c[1] * m * n
                    + c[0] * n * n
                ).roots(QQ):
                    yield canon(
                        int(root.numerator()),
                        m * int(root.denominator()),
                        n * int(root.denominator()),
                    )
    if R.degree() < 4:
        for root, _ in (a * t**2 + b[1] * t + c[2]).roots(QQ):
            if d * root**2 + e[1] * root + f[2] == 0:
                yield canon(int(root.numerator()), int(root.denominator()), 0)


def intersections(qs):
    assert all(q[0] for q in qs)
    V = list(map(prep, qs))
    pts = Counter()
    for i, j in combinations(range(len(V)), 2):
        for p in set(intersect(V[i], V[j])):
            for a, b, c, d, e, f in [qs[i], qs[j]]:
                x, y, z = p
                assert (a * x + b * y + c * z) * x + (d * y + e * z) * y + f * z * z == 0
            pts[p] += 1
    return pts


if __name__ == "__main__":
    with open(sys.argv[1]) as stream:
        qs = [list(map(int, l.split())) for l in stream]
    pts = intersections(qs)
    print(len(qs), len(pts), Counter(pts.values()))
    with open(sys.argv[2], "w") as out:
        for p, n in pts.items():
            if n >= 3:
                print(*p, n, file=out)
