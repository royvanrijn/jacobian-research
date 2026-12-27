#!/usr/bin/env python3
"""Check arithmetic for PLANAR_PARTIAL_DEGREE_TWENTY_SIX.md."""

from fractions import Fraction
from math import gcd

import sympy as sp


def profiles():
    def at(degree):
        return [(a, degree // u, u) for u in range(4, degree + 1)
                if degree % u == 0 for a in range(2, degree // u)
                if gcd(a, degree // u) == 1]

    assert at(25) == [(2, 5, 5), (3, 5, 5), (4, 5, 5)]
    assert at(26) == [] and at(27) == [(2, 3, 9)]
    directions = []
    for i in range(2, 5):
        d = gcd(4 * i - 1, i - 1)
        directions.append(((4 * i - 1) // d, (1 - i) // d))
    assert directions == [(7, -1), (11, -2), (5, -1)]
    assert [(i, j) for i in range(5) for j in range(i)
            if 5 * i - j == 5] == [(1, 0)]
    rows = []
    surviving = []
    for a, b, _ in at(25):
        n = a + b
        row = []
        for ell in (2, 3, 4):
            s = Fraction(5 * n - 4, ell * n - 1)
            assert n * (5 - ell * s) == 4 - s
            d = s.denominator
            row.append(d)
            if a % d == 0 or b % d == 0:
                surviving.append((a, ell, s))
        rows.append(row)
    assert rows == [[13, 20, 27], [5, 23, 31], [17, 26, 35]]
    assert surviving == [(3, 2, Fraction(12, 5))]


def scalar():
    a, B, U, C, z = sp.symbols("a B U C z", nonzero=True)
    b = 2 * a - 1
    s = (5 * a - 3) / b
    assert sp.cancel(b * (5 - 2 * s)) == 1
    assert sp.cancel((a + b) * (5 - 2 * s) - (4 - s)) == 0
    # z represents xi^b, C represents U^a, so U^b = C^2 / U.
    G, H = sp.symbols("G H")
    p_over_xi = B + C * z
    q = G + H * z + C**2 / U * z**2
    bracket = a * p_over_xi * z * sp.diff(q, z) - (
        p_over_xi + b * z * sp.diff(p_over_xi, z)) * q
    assert sp.expand(bracket - (
        -B * G + ((a - 1) * B * H - 2 * a * C * G) * z
        + (b * B * C**2 / U - a * C * H) * z**2)) == 0
    g = (a - 1) * b * B**2 / (2 * a**2 * U)
    faces = {H: b * B * C / (a * U), G: g}
    assert sp.cancel(bracket.subs(faces) + B * g) == 0
    assert sp.cancel(g**3 * U / (B * g)**2 - (a - 1) * b / (2 * a**2)) == 0
    assert sp.cancel(q.subs(faces).subs(z, -B / C) + g / b) == 0

    t, e, r, L, J = sp.symbols("t e r L J")
    h = t**2 - e * t + r
    f = t * h**2
    mate = t * h * (L * t + J)
    lhs = sp.Poly(sp.cancel(5 * mate.diff(t) - 4 * f.diff(t) * mate / f), t)
    assert lhs.degree() == 2 and lhs.nth(2) == -5 * J - 3 * L * e
    assert lhs.nth(1) == 6 * L * r + 2 * J * e
    assert sp.expand(5 * lhs.nth(1) + 2 * e * lhs.nth(2)
                     - 6 * L * (5 * r - e**2)) == 0


def pole_bounds():
    s = sp.Symbol("s")  # r = 2s
    low, high, order_w, index = 2, 14, 3, 2
    assert low + high == 16 and divmod(2 * order_w, index) == (3, 0)
    gap = (7 * s - 1) - (2 * s) * 3
    assert gap == s - 1 and gap.subs(s, 1) == 0
    assert 4 - 1 > 2


if __name__ == "__main__":
    profiles()
    scalar()
    pole_bounds()
    print("Profiles 25–27, double-root identities and trace orders passed.")
