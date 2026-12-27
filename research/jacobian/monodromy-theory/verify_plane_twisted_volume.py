#!/usr/bin/env python3
"""Exact rational specializations of the time matrix in PLANE_TWISTED_VOLUME.md."""

import sympy as sp
from flint import fmpq, fmpq_mat, fmpq_poly as Poly

x, y = sp.symbols("x y")


def coefficients(expr):
    """Coefficients of a polynomial in y, as polynomials in x."""
    p = sp.Poly(expr, x, y, domain=sp.QQ)
    out = [Poly() for _ in range(max(0, p.degree(y)) + 1)]
    for (i, j), a in p.terms():
        out[j][i] = fmpq(int(a.p), int(a.q))
    return out


def time_system(P, weights, s):
    """Compute B and all right sides for monic P, at a nonzero rational s."""
    p = coefficients(P)
    r = len(p) - 2
    s = fmpq(s)
    if not s or r < 1 or p[-1] != Poly(1):
        raise ValueError("Require s nonzero and P monic of y-degree at least two")

    def reduce_y(row):
        # To remove a y^k, add T_y(a y^(k-r)/(s*(r+1))).
        row = list(row) + [Poly() for _ in range(max(0, r - len(row)))]
        for k in range(len(row) - 1, r - 1, -1):
            t = row[k] / (s * (r + 1))
            for i in range(1, r + 2):
                row[k - r + i - 1] -= (s * i) * t * p[i]
            if k > r:
                row[k - r - 1] += (k - r) * t
            assert not row[k]
        return row[:r]

    columns = [
        reduce_y([Poly() for _ in range(j)] + [-s * a.derivative() for a in p])
        for j in range(r)
    ]
    return list(zip(*columns)), [reduce_y(coefficients(g)) for g in weights]


def relation(rows):
    """Return a checked polynomial dependence of r+1 polynomial rows of length r."""
    basis = []
    for i, row in enumerate(rows):
        v = row + [Poly(int(j == i)) for j in range(len(rows))]
        for k, w in basis:
            if not v[k]:
                continue
            divisor = v[k].gcd(w[k])
            u, t = v[k] // divisor, w[k] // divisor
            v = [t * a - u * b for a, b in zip(v, w)]
            common = Poly()
            for a in v:
                common = common.gcd(a)
                if common.degree() == 0:
                    break
            if common.degree() > 0:
                v = [a // common for a in v]
        pivot = next((k for k in range(len(row)) if v[k]), None)
        if pivot is None:
            result = v[len(row):]
            assert any(result)
            for k in range(len(row)):
                assert not sum((a * w[k] for a, w in zip(result, rows)), Poly())
            return result
        basis.append((pivot, v))
    raise AssertionError("Too many independent rows")


def dot(a, b):
    return sum((u * v for u, v in zip(a, b)), Poly())


def degree_bound(B, rhs, i):
    """A bound for the ith component valid for every constant combination of rhs."""
    r = len(B)
    rows = [[Poly(int(i == j)) for j in range(r)]]
    offsets = [[Poly()] for _ in rhs]
    for _ in range(r):
        a = rows[-1]
        rows.append([a[j].derivative() - dot(a, col) for j, col in enumerate(zip(*B))])
        for c, b in zip(offsets, rhs):
            c.append(c[-1].derivative() + dot(a, b))

    p = relation(rows)
    shift = max(u.degree() - j for j, u in enumerate(p) if u)
    indicial, falling = Poly(), Poly(1)
    for j, u in enumerate(p):
        if u and u.degree() - j == shift:
            indicial += falling * u[u.degree()]
        falling *= Poly([-j, 1])
    assert indicial
    bounds = [0]
    bounds.extend(int(z) for z, _ in indicial.roots() if z.denominator == 1)
    for c in offsets:
        v = dot(p, c)
        if v:
            bounds.append(v.degree() - shift)
    return max(bounds)


def certificate(P, weights, s=1):
    """Ranks of the differential system before and after adjoining each weight."""
    B, rhs = time_system(P, weights, s)
    r = len(B)
    bounds = [degree_bound(B, rhs, i) for i in range(r)]
    top = max(
        0,
        max(bounds) - 1,
        max(bounds) + max(a.degree() for row in B for a in row),
        max(a.degree() for col in rhs for a in col),
    )
    M = fmpq_mat((top + 1) * r, sum(d + 1 for d in bounds) + len(rhs))
    k = 0
    for j, d in enumerate(bounds):
        for h in range(d + 1):
            for i in range(r):
                for a, value in enumerate(B[i][j]):
                    M[(a + h) * r + i, k] = value
            if h:
                M[(h - 1) * r + j, k] += h
            k += 1
    ranks = [M.rank()]
    for col in rhs:
        for i, entry in enumerate(col):
            for a, value in enumerate(entry):
                M[a * r + i, k] = value
        k += 1
        ranks.append(M.rank())
    return bounds, ranks


def verify():
    H = x + y**2
    coordinate = y + H**2
    assert sp.expand(coordinate.diff(x) * (-H).diff(y) - coordinate.diff(y) * (-H).diff(x)) == 1
    positive = certificate(coordinate, [1])
    assert positive == ([0, 0, 0], [3, 3])
    print("Coordinate", positive)

    # Original coordinates X=x+y, Y=y. The linear substitution has determinant one.
    X = x + y
    S = X * y + 1
    w = 1 + X * S
    P = y * w**3 + S * (w**2 - sp.Rational(5, 3) * w - sp.Rational(1, 3))
    result = certificate(P, [1, X])
    assert result == ([2, 3, 4, 3, 2, 1, 0, 0, 0], [24, 25, 26])
    print("Briancon", result)

    # Exercise the s factor in T_y. The last weight is J(P,-x), hence exact.
    for twist in (-2, fmpq(3, 5)):
        repeat = certificate(P, [1, X, P.diff(y)], twist)
        assert repeat == (result[0], [24, 25, 26, 26])
        print("Briancon with exact control, s =", twist, repeat)


if __name__ == "__main__":
    verify()
