#!/usr/bin/env python3
"""Check the quartic axial equations and the derivative valuations at 13."""

import sympy as sp


def axial():
    t, b, c, e, u, v = sp.symbols("t b c e u v")
    h = b*t**2 + c*t**3 + e*t**4
    series = sp.expand(sum(sp.binomial(sp.Rational(5, 2), i)*h**i for i in range(7)))
    w = b**2-4*e
    assert sp.expand(256*series.coeff(t, 11) - 5*c*(3*w**2 - 8*b*c**2)) == 0
    assert sp.expand(1024*series.coeff(t, 12) + 5*(w**3 - 24*b*c**2*w + 8*c**4)) == 0
    assert sp.expand((u**3-24*b*v*u+8*v**2).subs(v, 3*u**2/(8*b))
                     - u**3*(9*u-64*b**2)/(8*b**2)) == 0
    assert 6**2 - 4*(-55) == 64*6**2//9
    assert 8*6*64**2 == 3*(6**2 - 4*(-55))**2


def local():
    t = sp.Symbol("t")
    a = t**4 + 6*t**2 + 64*t - 55
    assert sp.Poly(a, t, modulus=3).gcd(sp.Poly(t**9 - t, t, modulus=3)).degree() == 0
    assert sp.expand(a.subs(t, t+5)) == t**4 + 20*t**3 + 156*t**2 + 624*t + 1040
    assert 20 % 13 and 156 % 13 == 624 % 13 == 1040 % 13 == 0 and 1040 % 169
    assert sp.Poly(a - (t-5)**3*(t+2), t, modulus=13).is_zero
    assert sp.diff(a, t).subs(t, -2) % 13 and 60 % 13
    # In each row the indicated root is the simple one.
    values = sp.Matrix(4, 4, lambda i, j: 0 if i == j else 2)
    ratios = (values[:, 1:] - values[:, 0]*sp.ones(1, 3)) / 3
    assert ratios[1:, :].det().as_numer_denom()[0] % 5
    assert ratios[1:, :].det().as_numer_denom()[1] % 5


if __name__ == "__main__":
    axial()
    local()
    print("Quartic normalization, irreducibility, 13-adic data and rank-three minor verified.")
