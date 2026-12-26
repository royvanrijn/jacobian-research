#!/usr/bin/env python3
"""Exact arithmetic in PLANAR_SIXTEEN_TWENTY_FOUR_ROOTS.md, using SymPy."""

from fractions import Fraction
from math import gcd

import sympy as sp


def corners():
    rows = []
    for j in range(13, 57):
        if gcd(8, j) <= 2:
            continue
        for f1 in range(2, 8):
            f2, rem = divmod(j * f1, 8)
            denominator = 8 // gcd(8, f1)
            if rem or denominator == 2:
                continue
            g = gcd(f2 - 1, f1 - 1)
            rho, sigma = (f2 - 1) // g, (1 - f1) // g
            if rho > 8:
                continue
            for i0 in range(1, 8):
                for j0 in range(i0):
                    if rho * i0 + sigma * j0 == rho * 8 + sigma * j:
                        rows.append((j, f1, f2, rho, sigma, i0, j0, denominator))
    assert rows == [
        (16, 2, 4, 3, -1, 3, 1, 4),
        (16, 3, 6, 5, -2, 2, 1, 8),
        (20, 2, 5, 4, -1, 3, 0, 4),
        (24, 3, 9, 4, -1, 2, 0, 8),
        (28, 6, 21, 4, -1, 1, 0, 4),
        (56, 7, 49, 8, -1, 1, 0, 8),
    ]
    edges = [(4, 12, 4, 1)] + [
        (8, j, rho, k) for j, _, _, rho, _, k, _, q in rows if q != 8 or j >= 28
    ]
    ties = []
    for i, j, rho, k in edges:
        weight = rho * i - j
        deg, rem = divmod(i * (rho - 1), weight)
        assert not rem and gcd(i, k) == 1
        for m in range((i - k + deg - 2) // (deg - 1), i - k + 1):
            assert weight < m * (rho - 1)
            slope = Fraction(5 * weight - rho + 1, 5 * m - 1)
            if (2 * m) % slope.denominator == 0 or (3 * m) % slope.denominator == 0:
                ties.append((j, m, slope))
    assert ties == [(28, 7, Fraction(1, 2)), (56, 2, Fraction(11, 3))]


def double_roots():
    t, a, U = sp.symbols("t a U")
    P = U**2 * t * (t**3 - a)
    Q = U**3 * (t**6 - 3 * a * t**3 / 2 + 3 * a**2 / 8)
    bracket = sp.Rational(2, 3) * (2 * P * Q.diff(t) - 3 * P.diff(t) * Q)
    J = 3 * U**5 * a**3 / 4
    G = Q.subs(t, 0)
    assert sp.expand(bracket - J) == 0
    assert sp.rem(Q + G / 3, t**3 - a, t) == 0
    assert sp.cancel(G**3 * U / J**2) == sp.Rational(3, 32)

    p, q, d, e, l, m, h = sp.symbols("p q d e l m h")
    A = t**3 + p * t + q
    D = t**2 + d * t + e
    L = t**2 + l * t + m
    ode = sp.Poly((A * D.diff(t) - 6 * A.diff(t) * D) * L + 8 * A * D * L.diff(t), t)
    rem = sp.Poly(sp.rem(D**2 - h * A.diff(t), A, t), t)
    reduced = {
        l: -d / 8, m: (9*d**2 - 16*e + 96*p) / 128,
        h: (d**2 + 2*e - p) / 3, q: 2*d*(e - p),
    }
    for eq, var in zip([ode.nth(5), ode.nth(4), rem.nth(2), rem.nth(1)], reduced):
        assert sp.expand(eq.subs(reduced)) == 0
        assert eq.diff(var).is_number and eq.diff(var) != 0
    f = -645*d**2*e + 686*d**2*p - 48*e**2 + 64*e*p + 64*p**2
    g = -12*d**2*e + 11*d**2*p + 3*e**2 - 2*e*p + p**2
    assert sp.expand(128*ode.nth(3).subs(reduced) + 9*d*(17*d**2 - 560*e + 544*p)) == 0
    assert sp.expand(64*ode.nth(2).subs(reduced) + 3*f) == 0
    assert sp.expand(3*rem.nth(0).subs(reduced) - g) == 0
    assert sp.resultant(f.subs(d, 0), g.subs(d, 0), e) == 76032*p**4
    scale = {d: 1, e: (17 + 544*p) / 560}
    ff = sp.expand(f.subs(scale) * 9800 / 9)
    gg = sp.expand(g.subs(scale) * 313600 / 9)
    assert sp.resultant(ff, gg, p) == -6970094302617600000


def scalar_moment():
    t = sp.Symbol("t")

    def poly(coeffs):
        return sum(c * t**i for i, c in enumerate(coeffs))

    def bilinear(x, y):
        return sp.expand(x*y + 2*t*x*y.diff(t) - 3*t*x.diff(t)*y)

    E = poly([1, 21, 17, 29, 33, 0, 22, 1])
    F = poly([1, 14, 17, 12, 5, 24, 29, 35, 29, 12, 34])
    assert sp.Poly(bilinear(E, F) - 1, t, modulus=37).is_zero
    cols = [bilinear(t**i, F) for i in range(1, 7)] + [bilinear(E, t**j) for j in range(11)]
    assert sp.Matrix(17, 17, lambda i, j: cols[j].coeff(t, i)).det() % 37 == 16
    trace = 2 * sp.rem(t * F**2 * E.diff(t), E, t).coeff(t, 6)
    assert trace % 37 == 22


if __name__ == "__main__":
    corners()
    double_roots()
    scalar_moment()
    print("Six corner rows, two scalar slopes, double-root contradiction and nonzero moment verified.")
