"""Small exact checks for PLANAR_PAIRED_FIFTH.md."""

from fractions import Fraction as F

import sympy as sp


def slopes():
    ratios = [(s - 1) / (10 - 2 * s) for s in (F(i, 2) for i in range(3, 10))]
    assert all(r.denominator > 1 for r in ratios)
    assert ratios[-2:] == [F(3, 2), F(7, 2)]
    orders = []
    for l in range(1, 6):
        s = F(21, 5 * l - 1) if l > 1 else F(5)
        if l > 1:
            assert 5 * (5 - l * s) == 4 - s
            assert any(u * l % s.denominator == 0 for u in (2, 3)) == (l in (2, 3))
        if l <= 3:
            assert all(l - F(i) / s > -1 for i in range(6))
            orders.append(l - F(6) / s)
    assert orders == [F(-1, 5), F(-4, 7), F(-1)]


def identities():
    H, R, S, e, e0 = sp.symbols("H R S e e0")
    U = H**2 + R
    V = H**3 + 3 * H * R / 2 + S
    W = V**2 - U**3 + e * U + e0
    T0 = 8 * H * S - 3 * R**2 + 4 * e
    assert (
        sp.expand(
            W - (H**2 * T0 / 4 + R**3 / 8 + 3 * R * T0 / 8 - e * R / 2 + S**2 + e0)
        )
        == 0
    )
    k, M, N, T = sp.symbols("k M N T")
    assert (
        sp.expand(
            T0.subs({R: k * M, S: 3 * k**2 * N / 8})
            + k**3 * T / 2
            - 3 * k**2 * (H * N - M**2 + k * T / 6 + 4 * e / (3 * k**2))
        )
        == 0
    )
    E = H * N - M**2
    assert (
        sp.expand(H**2 * (N**2 - M * T) - M * (M**3 - H**2 * T) - 2 * M**2 * E - E**2)
        == 0
    )
    A, L, J, Z = sp.symbols("A L J Z")
    change = {
        H: A**3 * T + 3 * A**2 * L + 2 * A * J + Z,
        M: A**2 * T + 2 * A * L + J,
        N: A * T + L,
    }
    assert sp.expand((N**2 - M * T).subs(change) - L**2 + J * T) == 0
    assert sp.expand(E.subs(change) - Z * change[N] + (A * L + J) ** 2) == 0
    X, Y, h, t, t0, l, m, j, p, lam, delta, eps = sp.symbols(
        "X Y h t t0 l m j p lam delta eps"
    )
    sub = {A: X * Y + lam, T: h * Y**2 + t * Y + t0, L: l * Y + m, J: j * Y + p}
    z = X * l**2 / h
    u = 2 * l * (X * m + lam * l + j) / h - l**2 * (X * t + lam * h) / h**2
    sub[Z] = z * Y + u
    diff = sp.expand((Z * change[N] - (A * L + J) ** 2 + delta * T - eps).subs(sub))
    assert sp.degree(diff, Y) <= 2
    assert sp.expand(diff.coeff(Y, 2).subs(X, 0) + j**2 - delta * h) == 0


def quadratics():
    x, a, b, d, e = sp.symbols("x a b d e")
    ratios = []
    for h, B, vs in [
        (x**2 + a * x + b, x * (x**2 + a * x + b) * (x + d), (b, d)),
        ((x - 1) ** 2, x * (x - 1) * (x**2 + d * x + e), (d, e)),
    ]:
        f = x**3 * h
        rhs = sp.cancel(5 * B.diff(x) - 4 * f.diff(x) * B / f)
        assert sp.degree(rhs, x) == 2
        (sol,) = sp.solve([rhs.coeff(x, i) for i in (1, 2)], vs, dict=True)
        assert set(sol) == set(vs)
        assert sp.cancel(rhs.subs(sol)).free_symbols <= {a}
        assert sp.cancel(h.subs(sol).subs(x, 0)) != 0
        ratios.append(sp.cancel((B.diff(x) ** 2 / h**3).subs(sol).subs(x, 0)))
    assert ratios == [sp.Rational(1, 15), sp.Rational(9, 625)]
    print("Paired fifth bases, ratios", ratios)


if __name__ == "__main__":
    slopes()
    identities()
    quadratics()
