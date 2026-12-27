#!/usr/bin/env python3
"""The eightfold-root chart and the census through total degree 174."""

from fractions import Fraction as F
from math import gcd

import sympy as sp
from verify_total_degree_134 import options
from verify_total_degree_139 import splits


def census():
    rows = {}
    for degree, expected in [(171, 135), (172, 55), (173, 0), (174, 83)]:
        count = 0
        for n in range(3, degree // 3 + 1):
            if degree % n:
                continue
            for m in range(2, n):
                if gcd(m, n) != 1:
                    continue
                for a in range((29 + n) // n, (degree // n + 1) // 2):
                    count += 1
                    b = degree // n - a
                    if op := options(m, n, a, 1, b, -1):
                        rows[m, n, a, b] = op
        assert count == expected
    assert set(rows) == {(2, 3, 15, 42)}
    op = rows[2, 3, 15, 42]
    assert len(op) == 5
    passed = set()
    rejected = set()
    for s, j, P in op:
        assert s == F(1, 3) and j == 0
        for r in P:
            if 2 * r <= 3:
                continue
            v = F(13, 5 * r - 1)
            if (2 * r) % v.denominator and (3 * r) % v.denominator:
                rejected.add((r, v))
                break
        else:
            passed.add(P)
    assert rejected == {(6, F(13, 29)), (9, F(13, 44))}
    assert passed == {(8, 1, 1, 1, 1, 1, 1)}
    print("273 states, one row and one remaining partition checked.")


def opposite():
    for k in (5, 6, 7):
        op = splits(3 * k - 1, k, 1, -1)
        assert len(op) == {5: 8, 6: 7, 7: 8}[k]
        exceptional = []
        for r, j, P in op:
            t = 1 / (3 - r)
            assert t.denominator == 1 and 1 <= t < k
            assert max(j, *P) <= k - t
            # At equality choose an integral center, including the zero root.
            if max(j, *P) == k - t:
                assert j == k - t or r == 2
            else:
                exceptional.append((r, j, P))
        assert set(exceptional) == (
            {(F(5, 2), 1, (2,)), (F(5, 2), 1, (1, 1))} if k == 5 else set()
        )
        assert {1 / (3 - r) for r, _, _ in op} == set(range(1, k))
    print("Opposite splits for k=5,6,7 and both strict cases checked.")


def squares():
    z, n = sp.symbols("z n")
    assert [(d, (13 - d) // 3) for d in range(7, 14) if (13 - d) % 3 == 0] == [
        (7, 2),
        (10, 1),
        (13, 0),
    ]
    G = 1 + z
    H = 1

    def mate():
        return sp.expand(3 * z * H * G.diff(z) + (z * sp.diff(H, z) - 13 * H) * G + 13)

    for i in range(1, 11):
        H += mate().coeff(z, i) * z**i / (13 - i)
    assert mate() == 0 and sp.degree(H, z) == 10
    R = H + n * z**4
    S = 1
    for i in range(1, 6):
        S += sp.expand(R - S**2).coeff(z, i) * z**i / 2
    tail = sp.expand(R - S**2)
    assert all(tail.coeff(z, i) == 0 for i in range(6))
    c6, c7 = [sp.primitive(tail.coeff(z, i))[1] for i in (6, 7)]
    assert c6 == -853079040 * n + 894807979
    assert c7 == 176242176 * n - 227644157
    assert sp.gcd(c6, c7) == 1
    print("Degree-ten mate and incompatible square coefficients checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    census()
    opposite()
    squares()
