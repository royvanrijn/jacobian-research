#!/usr/bin/env python3
"""Exact tests for the partial degree 27 proof, with SymPy and Singular."""

from fractions import Fraction
from math import gcd
import subprocess

import sympy as sp


def corners():
    rows = []
    survivors = []
    for i in range(4, 10):
        for j in range(i + 1, i * (i - 1) + 1):
            if i + j <= 20 or gcd(i, j) <= 2:
                continue
            for u in range(2, i):
                v, rem = divmod(j * u, i)
                q = i // gcd(u, i)
                if rem or q < 3 or 9 % q or (q == 9 and 3 * (9 + j) <= 100):
                    continue
                g = gcd(u - 1, v - 1)
                rho, h = (v - 1) // g, (u - 1) // g
                if rho > i:
                    continue
                for k in range(1, i):
                    b = rho * k - (rho * i - h * j)
                    if b % h or not 0 <= b < h * k:
                        continue
                    assert gcd(i, k) == 1
                    L = Fraction(rho * i, h) - j
                    gap = Fraction(rho, h) - 1
                    deg = i * gap / L
                    assert deg.denominator == 1 and deg == u
                    start = (i - k + u - 2) // (u - 1)
                    assert L / start < gap
                    rows.append((i, j, u, rho, h, k, b // h, start))
                    for m in range(start, (i - k) // h + 1):
                        s = (5 * L - gap) / (5 * m - 1)
                        den = (h * s).denominator
                        if (2 * m) % den == 0 or (3 * m) % den == 0:
                            survivors.append((j, rho, h, m, s))
    print("Primitive corner rows", rows)
    assert len(rows) == 12
    assert survivors == [(24, 3, 1, 8, Fraction(1, 3)),
                         (36, 9, 2, 4, Fraction(1))]


def singular(variables, equations, commands, expected):
    def polynomial(e):
        return str(sp.expand(sp.together(e).as_numer_denom()[0])).replace("**", "^")

    source = ("ring r=0,(" + ",".join(map(str, variables)) + "),dp;\n"
              "option(redSB);\nideal I=" + ",\n".join(map(polynomial, equations))
              + ";\nideal G=std(I);\n" + commands + "\nquit;\n")
    result = subprocess.run(["Singular", "-q"], input=source, text=True,
                            capture_output=True, check=True)
    assert not result.stderr and result.stdout.split() == expected, result


def scalar_trace():
    t, a, b, c, d = sp.symbols("t a b c d")
    e = [1, a, b, c, d, 1]
    f = [0] * 8 + [1]

    def row(k):
        return sp.expand(sum((2*j - 1 - 3*i) * e[i] * f[j]
                             for i in range(6) for j in range(9) if i+j == k))

    for j in reversed(range(8)):
        f[j] = sp.expand(row(5 + j) / (16 - 2*j))
        assert row(5 + j) == 0
    E = sum(e[i] * t**i for i in range(6))
    F = sum(f[j] * t**j for j in range(9))
    R = sp.rem(F, E, t)
    W = sp.rem(sp.rem(R * R, E, t) * sp.diff(E, t), E, t)
    moment = sp.expand(f[0]**2 + 3 * sp.expand(W).coeff(t, 4))
    equations = [row(k) for k in range(1, 5)] + [moment]
    singular([a, b, c, d], equations, "size(G); G[1];", ["1", "1"])
    print("The scalar equations and zero trace generate the unit ideal.")


def system_135():
    # Normalization of Section 5 of Niedbala Giraudin, Hexagon 2611.00733v2.
    x, z, k = sp.symbols("x z k")
    a = sp.symbols("a0:12")
    b = sp.symbols("b0:7")
    u = x**12 + sum(value*x**i for i, value in enumerate(a))
    v = x**8 + sum(value*x**i for i, value in enumerate(b))

    def top(U, V):
        return sp.expand(3*U*V.diff(x) - 2*U.diff(x)*V)

    equations = sp.Poly(top(u, v) - 1, x).all_coeffs()
    assert len(equations) == 19
    singular(list(reversed(a + b)), equations, "dim(G); vdim(G);", ["0", "19"])

    # Use the printed monic degree-eight member and recover the other
    # member by descending coefficients, retaining the final bracket check.
    v = (256*x**8 + 5376*x**6 + 5632*x**5 + 37856*x**4 + 108288*x**3
         + 107536*x**2 + 437728*x + 268777) / 256
    u = x**12
    for i in reversed(range(12)):
        u -= x**i * top(u, v).coeff(x, i+7) / (24 - 2*i)
    J = top(u, v)
    assert J == 2**19 * 27 * 19 and v.coeff(x, 6) == 21
    variables = []

    def terms(name, degrees, power):
        result = 0
        for i in degrees:
            c = sp.Symbol(name + str(i))
            variables.append(c)
            result += c * x**i * z**power
        return result

    U = (z**3*u + terms("s", [i for i in range(13) if i != 8], 2)
         + terms("t", range(13), 1) + terms("u", range(1, 14), 0))
    V = z**2*v + terms("v", range(9), 1) + terms("w", range(1, 9), 0)
    variables.append(k)
    residual = U.diff(z)*V.diff(x) - U.diff(x)*V.diff(z) - J*(z**2-k-x)**2
    equations = sp.Poly(residual, z, x).coeffs()
    assert (len(variables), len(equations)) == (56, 82)
    singular(list(reversed(variables)), equations, "size(G); G[1];", ["1", "1"])
    print("Leading algebra dimension 19. All 82 extension equations give the unit ideal.")


def short_series():
    # Negative coefficients of D^2 determine d[-4],...,d[-10].
    a, b, c, d, e = sp.symbols("a b c d e")
    values = {3: 1, 2: 0, 1: a, 0: b, -1: c, -2: d, -3: e}

    def coefficient(power, degree):
        if power == 1:
            return values.get(degree, 0)
        return sp.expand(sum(values[j] * coefficient(power-1, degree-j)
                             for j in values))

    for i in range(1, 8):
        values[-3-i] = -coefficient(2, -i) / 2
        assert coefficient(2, -i) == 0
    p = a*c**2 + 2*c*e + d**2
    q = b*c**2 - 2*d*e
    assert coefficient(3, -1) == 3*p/2
    assert coefficient(3, -2) == -3*q/2
    assert sp.expand(coefficient(3, -4) + 3*(c**2*d + b*p - a*q)/2) == 0
    assert sp.expand(d*p + c*q - (d**3 + a*c**2*d + b*c**3)) == 0

    y = sp.Symbol("y")
    g = -(35 - 42*y + 54*y**2 - 81*y**3 + 243*y**4) / 910
    h = y**8 * (y+1)
    f = y * (y+1) * g
    assert sp.cancel(6*f.diff(y) - 4*h.diff(y)*f/h) == 1
    assert sp.gcd(g, g.diff(y)) == 1 and g.subs(y, 0) and g.subs(y, -1)
    assert 22 + 6*8 > 66 and 9*8 > 66
    assert max(22+8+6*7+4, 12+9*7) < 66+3*4
    print("Centered Laurent coefficients, squarefree quartic and final bounds passed.")


if __name__ == "__main__":
    corners()
    scalar_trace()
    short_series()
    system_135()
