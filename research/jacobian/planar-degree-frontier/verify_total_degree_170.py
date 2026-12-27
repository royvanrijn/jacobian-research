#!/usr/bin/env python3
"""Check the new census through 170, two square faces and the octic test."""

from fractions import Fraction as F
from itertools import combinations
from math import gcd, prod
from subprocess import run

import sympy as sp
from verify_total_degree_134 import options


def census():
    states = []
    for degree, count in [(168, 204), (169, 44), (170, 126)]:
        start = len(states)
        for n in range(3, degree // 3 + 1):
            if degree % n:
                continue
            for m in range(2, n):
                if gcd(m, n) != 1:
                    continue
                for a in range((29 + n) // n, (degree // n + 1) // 2):
                    states.append((m, n, a, degree // n - a))
        assert len(states) - start == count
    rows = {r: op for r in states if (op := options(*r[:3], 1, r[3], -1))}
    assert {r: len(c) for r, c in rows.items()} == {
        (2, 3, 12, 44): 5,
        (2, 3, 14, 42): 2,
        (2, 3, 16, 40): 3,
        (2, 3, 21, 35): 1,
        (2, 7, 6, 18): 7,
        (3, 7, 6, 18): 7,
        (3, 4, 9, 33): 2,
    }
    rejected = set()
    kept = set()
    for (m, n, a, b), op in rows.items():
        for s, j, P in op:
            if not s:
                assert a == 6
                assert sorted(r for r in (j, *P) if r) in ([1, 2, 15], [3, 15])
                continue
            k = a - s * (b - j)
            assert k.denominator == 1 and k > 0
            k = int(k)
            if gcd(k, *P) > 1:
                assert a == 14
                kept.add((a, s, j, P))
                continue
            L = a / s - b
            g = 1 / s - 1
            for r in sorted({k, *P}, reverse=True):
                if r * g <= L:
                    continue
                z = s.numerator * ((m + n) * L - g) / ((m + n) * r - 1)
                if (m * r) % z.denominator and (n * r) % z.denominator:
                    rejected.add((a, s, r, z))
                    break
            else:
                kept.add((a, s, j, P))
    assert rejected == {
        (9, F(5, 21), 4, F(152, 27)),
        (9, F(1, 5), 8, F(16, 11)),
        (12, F(1, 4), 4, F(17, 19)),
        (12, F(1, 4), 8, F(17, 39)),
        (16, F(3, 8), 4, F(35, 19)),
        (16, F(1, 3), 12, F(38, 59)),
    }
    assert kept == {
        (12, F(1, 4), 0, (7, 1, 1, 1, 1)),
        (14, F(1, 4), 2, (10,)),
        (14, F(2, 7), 0, (6,)),
        (16, F(3, 8), 0, (3, 1, 1)),
        (21, F(4, 7), 0, (5,)),
    }
    for m in [2, 3]:
        assert options(m, 7, 6, 1, 15, F(0)) == (
            (F(1, 3), 0, (4, 1) if m == 2 else (5,)),
        )
    print(
        "Census 204 + 44 + 126 states, seven rows, scalar cuts and height 15 checked."
    )


def square_paths():
    def paths(a, e, b, prev):
        return {
            (s, tuple(sorted(d for d in (j, *P) if d))) if j is not None else (s, ())
            for s, j, P in options(2, 3, a, e, b, prev)
        }

    assert paths(24, 4, 10, F(1, 4)) == {(F(1, 2), (1, 1, 1, 1, 6))}
    assert options(2, 3, 16, 4, 6, F(1, 2)) == ((F(5, 8), 0, (3,)),)
    assert paths(17, 8, 3, F(5, 8)) == {(F(11, 16), ())}
    assert paths(26, 7, 6, F(2, 7)) == {
        (F(3, 7), (1, 1, 4)),
        (F(3, 7), (1, 5)),
        (F(4, 7), (3, 3)),
        (F(3, 5), (1, 1)),
    }
    for a, e, b, prev in [
        (23, 7, 5, F(3, 7)),
        (14, 7, 3, F(4, 7)),
        (5, 7, 1, F(3, 5)),
        (25, 35, 1, F(3, 5)),
    ]:
        assert paths(a, e, b, prev) == {(F(9, 14), ())}
    print("Square-face continuations checked (partitions per orbit).")


def three_three():
    x, t = sp.symbols("x t")
    H = t**2 - 1
    K = t * (16 * t**6 - 56 * t**4 + 70 * t**2 - 35)
    assert sp.expand(2 * H * K.diff(t) - 7 * H.diff(t) * K) == 70
    p = 263
    assert sp.isprime(p)
    rr = [i for i in range(p) if int(K.subs(t, i)) % p == 0]
    assert rr == [0, 62, 111, 117, 146, 152, 201]
    for roots in combinations(rr, 3):
        q = prod((1 - r) * pow(-1 - r, -1, p) for r in roots) % p
        assert (pow(q, 7, p) == p - 1) == (0 in roots and sum(roots) == p)
    r = sp.Symbol("r")
    f = x**4 + r * x**3 + 5 * r**2 * x**2 / 8 + 3 * r**3 * x / 32
    f = sp.expand(f.subs(x, x - r / 4))
    assert f.coeff(x, 2) == r**2 / 4 and f.coeff(x, 1) == -3 * r**3 / 32
    print("Septic, all 35 factors modulo 263 and the depressed coefficients checked.")


def coefficients(f, x, d, k):
    """Polynomial and first k negative coefficients of a monic depressed f^(3/2)."""
    tail = f - x ** (2 * d)
    assert sp.degree(tail, x) <= 2 * d - 2
    ex = sp.expand(
        sum(
            sp.binomial(sp.Rational(3, 2), j) * tail**j * x ** (d * (3 - 2 * j))
            for j in range((3 * d + k) // 2 + 1)
        )
    )
    return {i: ex.coeff(x, i) for i in range(-k, 3 * d + 1)}


def five_one():
    x, A, B, C, D, E, R, M, T = sp.symbols("x A B C D E R M T")
    f = (x**3 + A * x + B) ** 2 + 2 * C * x**2 + 2 * D * x + 2 * (A * C + E)
    g = coefficients(f, x, 3, 3)
    assert sp.expand(2 * g[-1] - 3 * (A * C**2 + 2 * C * E + D**2)) == 0
    assert sp.expand(2 * g[-2] + 3 * (B * C**2 - 2 * D * E)) == 0
    sub = {A: M - 3 * R**2, B: 2 * R**3 - M * R, D: R * C, E: -C * (M - 2 * R**2) / 2}
    assert sp.expand(8 * g[-3].subs(sub) + C**2 * (4 * C - 3 * M**2)) == 0
    G = sum(g[i] * x**i for i in range(10))
    f0 = f.subs({C: 0, D: 0})
    g0 = G.subs({C: 0, D: 0})
    assert (
        sp.expand(
            2 * f0 * g0.diff(x) - 3 * f0.diff(x) * g0 - 12 * E**2 * (3 * x**2 + A)
        )
        == 0
    )
    f, g = sp.expand(f.subs(sub)), sp.expand(G.subs(sub))
    J = sp.expand(
        T * (f.diff(x) * g.diff(R) - g.diff(x) * f.diff(R))
        + 2 * f * g.diff(x)
        - 3 * f.diff(x) * g
    )
    assert sp.degree(J, x) == 2
    assert sp.expand(J.coeff(x, 2) + 3 * C**2 * (4 * C - 3 * M**2)) == 0
    L = 16 * C**2 * M + 4 * C * M**3 - 12 * M**5
    L += 9 * C**2 * (R + T) ** 2 + 72 * C * M**2 * R * (R - T) + 36 * M**4 * R**2
    assert sp.expand(sp.discriminant(J, x) - 9 * C**4 * L) == 0
    assert (
        sp.factor((L - L.subs({R: 0, T: 0})).subs(T, 3 * R))
        == 36 * R**2 * (2 * C - M**2) ** 2
    )
    assert (
        sp.rem(L - C**2 * (-24 * M + 9 * (T - 3 * R) * (T - 11 * R)), M**2 - 2 * C, M)
        == 0
    )
    print("Sextic Laurent coefficients and discriminant checked.")


def five_orbit():
    x, s, A, B, C, a, b, c, h, f = sp.symbols("x s A B C a b c h f")
    y = x * x + A
    U = y * y + B * x + C
    V = (
        y**3
        + 3 * y * (B * x + C) / 2
        + 3 * B**2 / 8
        + h * (x**3 + 3 * A * x / 2 + 3 * B / 4)
        + f * x
    )

    def deriv(q):
        return (
            q.diff(A) * a
            + q.diff(B) * b
            + q.diff(C) * c
            + q.diff(h) * 6 * h
            + q.diff(f) * 10 * f
        )

    J = sp.expand(
        U.diff(x) * deriv(V)
        - V.diff(x) * deriv(U)
        + 8 * U * V.diff(x)
        - 12 * V * U.diff(x)
    )
    assert sp.degree(J, x) == 2
    A1, A2, A3, A4 = sp.symbols("A1:5")
    B1, B2, B3 = sp.symbols("B1:4")
    C1, C2, C3, C4, C5 = sp.symbols("C1:6")
    d = sp.Symbol("d")
    u = -1 + A1 * s + A2 * s**2 + A3 * s**3 + A4 * s**4
    v = s**3 * (1 + B1 * s + B2 * s**2 + B3 * s**3)
    w = s**3 * (-1 + C1 * s + C2 * s**2 + C3 * s**3 + C4 * s**4 + C5 * s**5)
    vals = {A: u, B: v, C: w, h: 3 * s**6 / 4, f: d * s**10}
    vals.update({j: s * sp.diff(vals[t], s) for t, j in [(A, a), (B, b), (C, c)]})
    E = [
        sp.Poly(sp.cancel(J.coeff(x, i).subs(vals) / s**6), s).as_expr()
        for i in [2, 1, 0]
    ]
    assert [r.coeff(s, 0) for r in E] == [-15, 30, -15]
    N = E[1] / 30
    Y = sp.expand(N**2 + u)
    BC = sp.expand((v * N + w) / s**3)
    sol = {}
    for i, variables in [
        (1, [C1, A1, B1]),
        (2, [C2, A2, B2]),
        (3, [C3]),
        (4, [C4]),
        (5, [C5]),
    ]:
        for expr, key in zip((E[0], Y, BC), variables):
            r = sp.expand(expr.coeff(s, i).subs(sol))
            assert sp.degree(r, key) == 1 and r.coeff(key).is_number
            sol[key] = sp.expand(-r.subs(key, 0) / r.coeff(key))
            sol = {g: sp.expand(l.subs(key, sol[key])) for g, l in sol.items()}
    assert sol == {
        A1: 0,
        A2: 0,
        B1: 0,
        B2: 0,
        C1: 0,
        C2: 0,
        C3: 3 * A3 / 4 + B3 + sp.Rational(3, 4),
        C4: 3 * A4 / 4 + 2 * d / 3,
        C5: 0,
    }
    N = sp.expand(N.subs(sol))
    assert sp.expand(1440 * N.coeff(s, 8) - (9 * A4 + 8 * d) ** 2) == 0
    disc = sp.expand(E[2].subs(sol) + 15 * N**2)
    assert (
        sp.expand(disc.coeff(s, 8).subs(d, -9 * A4 / 8) - sp.Rational(108, 80) * A4**2)
        == 0
    )
    assert not disc.coeff(s, 11).subs({d: 0, A4: 0})
    print("Quartic bracket through degree eleven and the forced zero checked.")


def octic():
    x, A, B, C, D, E, F0, G = sp.symbols("x A B C D E F G")
    L = x**4 + A * x**2 + B * x + C
    W = D / x + E / x**2 + F0 / x**3 + G / x**4
    for i in range(-1, -5, -1):
        W -= sp.expand(2 * L * W + W**2).coeff(x, i) / 2 * x ** (i - 4)
    M = sp.expand(3 * L * W**2 / 2 + W**3)
    eq = [2 * M.coeff(x, -i) for i in range(1, 6)]
    assert (
        sp.expand(eq[0] - 3 * (2 * A * D * E + B * D**2 + 2 * D * G + 2 * E * F0)) == 0
    )
    assert sp.expand(eq[1] - 3 * (A * E**2 - C * D**2 + 2 * E * G + F0**2)) == 0
    assert sp.expand(eq[2] + 3 * B * E**2 + 6 * C * D * E + D**3 - 6 * F0 * G) == 0
    assert sp.expand(eq[4].subs({D: 0, F0: 0, B: 0})) == 0
    assert sp.expand(eq[4].subs({D: 0, E: 0, F0: 0})) == 0
    R, u, v = sp.symbols("R u v")
    Y = R**2 + u
    Z = R * Y + v
    sub = {
        E: R * D,
        F0: Y * D,
        G: Z * D,
        B: -2 * A * R - 2 * Z - 2 * R * Y,
        C: A * R**2 + 2 * R * Z + Y**2,
    }
    assert sp.expand(eq[2].subs(sub) + D**2 * (D - 6 * u * v)) == 0
    N = A + 3 * R**2 + 3 * Y
    assert (
        sp.expand(
            (eq[3].subs(sub) + 3 * D**2 * ((N - u) * u**2 - (2 * R * u - v) ** 2)).subs(
                D, 6 * u * v
            )
        )
        == 0
    )
    assert sp.expand((eq[4].subs(sub) + D**3 * N).subs(D, 6 * u * v)) == 0
    print("Octic Laurent identities through the fifth negative coefficient checked.")


def mate():
    z, a, b, c = sp.symbols("z a b c")
    G = 1 + a * z + b * z**2 + c * z**3
    H = 1

    def ode():
        return sp.expand(4 * z * H * G.diff(z) + (z * sp.diff(H, z) - 17 * H) * G + 17)

    for j in range(1, 6):
        H += sp.expand(ode().coeff(z, j) / (17 - j)) * z**j
    assert sp.degree(ode(), z) == 7 and sp.expand(ode() / z**6).is_polynomial(z)
    eq = [sp.primitive(ode().coeff(z, j))[1] for j in (6, 7)] + [
        z * c * H.coeff(z, 5) - 1
    ]

    def gb(t):
        return sp.groebner(
            [e.subs(a, t) for e in eq], z, c, b, order="grevlex", domain=sp.QQ
        )

    assert list(gb(0)) == [1]
    g = gb(1).fglm("lex")
    assert len(g) == 3 and sp.degree(g[1], c) == 1 and sp.expand(g[1]).coeff(c) == 1
    assert g[1].free_symbols == {b, c}
    assert sp.degree(g[2], b) == 7 and g[2].free_symbols == {b}
    assert sp.Poly(g[2], b).is_irreducible
    p = 83
    assert sp.isprime(p)
    sol = {a: 1, b: -26, c: 20}
    for l in [g[1], g[2], H]:
        assert all(sp.denom(k) % p for k in sp.Poly(l, z, c, b, a).coeffs())
    for l in (g[1], g[2]):
        assert sp.numer(l.subs(sol)) % p == 0
    h = sp.Poly(H.subs(sol), z).clear_denoms()
    h0 = h[1].set_domain(sp.ZZ).set_modulus(p).mul_ground(pow(int(h[0]), -1, p))
    g0 = sp.Poly(G.subs(sol), z, modulus=p)
    assert h0.as_expr() == 27 * z**5 - 9 * z**4 + 11 * z**3 + 37 * z**2 - 6 * z + 1
    assert set(g0.ground_roots()) == {-5, -18, 16}
    print("Septic field for the mate, and splitting specialization at 83 checked.")
    return z, h0, g0


def square_test():
    z, H, G = mate()
    for i in range(4):
        for sub in combinations(G.ground_roots(), i):
            D = sp.Poly(prod(z - r for r in sub), z, modulus=83)
            W = [H**2, H * (G // D), D**4 * sp.Poly(z**4, z, modulus=83)]
            N = max(5, 2 * i + 2)
            mat = (
                sp.Matrix(3, 2 * N + 1, lambda j, k, W=W: W[j].nth(k))
                .to_DM()
                .convert_to(sp.GF(83))
                .nullspace()
                .to_Matrix()
            )
            assert mat.rows == 2 * N - 2
            xx = sp.symbols("w0:" + str(N + 1))
            V = sp.Poly(sum(z**j * u for j, u in enumerate(xx)) ** 2, z)
            C = mat * sp.Matrix([V.nth(j) for j in range(2 * N + 1)])
            prog = (
                f"ring r=83,({','.join(map(str, xx))}),dp;ideal I="
                + ",".join(str(r).replace("**", "^") for r in C)
                + ";ideal L=std(I);print(dim(L));print(mult(L));quit;\n"
            )
            out = run(
                ["Singular", "-q"],
                input=prog,
                text=True,
                capture_output=True,
                check=True,
            )
            assert not out.stderr and out.stdout.split() == ["1", "3"]
    print("All eight projective square tests have dimension zero and length three.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    census()
    square_paths()
    three_three()
    five_one()
    five_orbit()
    octic()
    square_test()
