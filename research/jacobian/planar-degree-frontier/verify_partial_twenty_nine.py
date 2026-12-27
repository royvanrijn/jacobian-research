#!/usr/bin/env python3
"""Degree 29. Exact corner tests, two normalized ideals and a boundary control."""

from fractions import Fraction
from math import gcd

import sympy as sp

from verify_partial_twenty_seven import singular


def corners():
    assert [(a, n//u, u) for n in (28, 29) for u in range(4, n+1)
            if n % u == 0 for a in range(2, n//u) if gcd(a, n//u) == 1] == [
                (2, 7, 4), (3, 7, 4), (4, 7, 4), (5, 7, 4), (6, 7, 4), (3, 4, 7)]
    rows = []
    for j in range(21, 43, 7):
        for u in range(2, 7):
            v = u * j // 7
            e = gcd(u-1, v-1)
            rho, h = (v-1)//e, (u-1)//e
            if rho > 7:
                continue
            for k in range(1, 7):
                low, rem = divmod(rho*k - (7*rho - j*h), h)
                if rem or not 0 <= low < k:
                    continue
                L = Fraction(7*rho, h) - j
                gap = Fraction(rho, h) - 1
                assert gcd(7, k) == 1 and 7*gap == L*u
                start = (7 - k + u - 2)//(u - 1)
                denominators = []
                for m in range(start, (7-k)//h + 1):
                    assert L < m*gap
                    s = (7*L-gap)/(7*m-1)
                    d = (h*s).denominator
                    assert (3*m) % d and (4*m) % d
                    denominators.append(d)
                rows.append((j, u, rho, h, k, low, start, denominators))
    print("Gcd seven", rows)
    assert len(rows) == 6


def control():
    x, y, t = sp.symbols("x y t")
    U = (x**3*y + (2*y**3+t)*x**2 + (4*y**5/3+8*t*y**2/7)*x
         + 8*y**7/21 + 2*t*y**4/7 - 24*t**2*y/49)
    V = x**2*y + (y**3+3*t/7)*x + 2*y**5/5
    bracket = U.diff(x)*V.diff(y) - U.diff(y)*V.diff(x)
    assert sp.expand(bracket - x**4*y - 11*t*x**3/7 - 72*t**3/343) == 0
    assert U.coeff(x, 2).subs(y, 0) - V.coeff(x, 1).subs(y, 0) == 4*t/7
    print("The relaxed system admits the displayed family.")


def leading():
    x, y, u, v, w, d, e = sp.symbols("x y u v w d e")
    U = x**3*y + u*x**2*y**3 + v*x*y**5 + w*y**7
    V = x**2*y + d*x*y**3 + e*y**5
    residual = U.diff(x)*V.diff(y) - U.diff(y)*V.diff(x) - x**4*y
    eq = sp.Poly(residual, x, y).coeffs()
    assert eq == [8*d-4*u, 3*d*u+15*e-9*v, -2*d*v+10*e*u-14*w, -7*d*w+5*e*v]
    last = eq[-1].subs(w, (5*e*u-d*v)/7).subs(v, (3*d*u+15*e)/9).subs(u, 2*d)
    assert sp.expand(3*last - (d**2-5*e)*(2*d**2-5*e)) == 0


def extension(e):
    x, y = sp.symbols("x y")
    v = (2+5*e)/3
    w = (10*e-v)/7
    names = []

    def terms(name, degree, skip=()):
        result = 0
        for i in range(degree+1):
            if i not in skip:
                c = sp.Symbol(name+str(i))
                names.append(c)
                result += c*y**i
        return result

    U = (x**3*y + x**2*(2*y**3+terms("a", 2, (1,)))
         + x*(v*y**5+terms("b", 4)) + w*y**7 + terms("c", 6, (0,)))
    V = x**2*y + x*(y**3+terms("d", 2)) + terms("e", 4, (0,)) + e*y**5
    residual = U.diff(x)*V.diff(y) - U.diff(y)*V.diff(x) - x**4*y - 1
    equations = [term for (i, k), term in sp.Poly(residual, x, y).terms() if k or i == 0]
    equations.append(U.coeff(x, 2).subs(y, 0) - V.coeff(x, 1).subs(y, 0))
    assert (len(names), len(equations)) == (20, 22)
    singular(list(reversed(names)), equations, "size(G); G[1];", ["1", "1"])
    print("Unit ideal with boundary equality at e =", e)


if __name__ == "__main__":
    corners()
    control()
    leading()
    for numerator in (1, 2):
        extension(sp.Rational(numerator, 5))
